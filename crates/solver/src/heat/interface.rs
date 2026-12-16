//! Plane thermal interfaces. The weak contribution of q = h(T_A - T_B)
//! entering B and leaving A is ∫ h bᵀ b dA with b = [N_A, -N_B]
//! (Galerkin boundary term, Hughes, The Finite Element Method, ch. 2).
//! Integrate both traces on one overlap (Puso & Laursen 2004, §3,
//! as in fieldcraft_fem::mortar). No constraint rows or multiplier basis.
//! All faces on each side must lie in one plane. Check coverage per face
//! and disallow self-overlap so holes cannot be masked by duplicate areas.
//!
//! The local mean-temperature approximation for a thin layer follows
//! Fourier's law. For diffuse gray parallel plates with unit view factor,
//! use the two-surface resistance network (Bergman et al., Fundamentals
//! of Heat and Mass Transfer, 7th ed., ch. 13). Evaluate both temperatures
//! at the same quadrature point, before taking powers or sampling a table.
use super::{HeatMesh, InterfaceFlow, TransferComponents, tie_faces};
use crate::sparse::{Csr, add_block};
use crate::{Error, Limits, Result};
use fieldcraft_fem::contact::{Grid, bounds};
use fieldcraft_fem::frame::{Vec3, dot, norm, scale, sub, unit};
use fieldcraft_fem::mortar::{area_vector, integrate_faces};
use fieldcraft_fem::{DofLayout, DofSet};
use fieldcraft_model::{Model, Resolved, STEFAN_BOLTZMANN, TemperatureTable, ThermalCoupling};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone)]
pub(super) struct Interface {
    name: String,
    radiative_coupling: Option<String>,
    surface_a: String,
    surface_b: String,
    area: f64,
    constant: f64,
    layer: Option<(TemperatureTable, f64)>,
    es: f64,
    pub blocks: Vec<Block>,
}

#[derive(Debug, Clone)]
pub(super) struct Block {
    pub nodes: Vec<usize>,
    pub matrix: Vec<f64>,
    // The integral of h b, for the power from A to B.
    weights: Vec<f64>,
    split: usize,
    samples: Vec<Sample>,
}

#[derive(Debug, Clone)]
struct Sample {
    weight: f64,
    // At most two four-node faces. The B trace carries the opposite sign.
    trace: [f64; 8],
}

/// Accumulate the nonlinear loss and the action of its symmetric linearization.
pub(super) struct Assembly<'a> {
    pub loss: &'a mut [f64],
    pub tangent: Option<(&'a mut Csr, &'a DofLayout, f64, &'a mut [f64])>,
}

impl Interface {
    pub fn nonlinear(&self) -> bool {
        self.layer.is_some() || self.es > 0.0
    }

    pub fn radiation_area(&self) -> f64 {
        self.es * self.area
    }

    pub fn exchange(&self, t: &[f64], mut assembly: Option<Assembly<'_>>) -> Result<TransferComponents> {
        let mut totals = TransferComponents { h_cond: self.constant, ..Default::default() };
        for block in &self.blocks {
            fieldcraft_model::progress::check()?;
            let n = block.nodes.len();
            let mut temperatures = [0.; 8];
            for (v, i) in temperatures.iter_mut().zip(&block.nodes) {
                *v = *t.get(*i).ok_or_else(|| Error::Internal("thermal interface node".into()))?;
            }
            let mut matrix = [0.; 64];
            for point in &block.samples {
                let mut a = 0.;
                let mut b = 0.;
                for (i, (v, ni)) in temperatures.iter().zip(point.trace).take(n).enumerate() {
                    if i < block.split {
                        a += ni * v;
                    } else {
                        b -= ni * v;
                    }
                }
                if !(a.is_finite() && b.is_finite() && a >= 0. && b >= 0.) {
                    return Err(Error::Invalid(format!("thermal coupling `{}`: expected finite absolute temperatures in kelvin", self.name)));
                }
                let hc = self.layer.as_ref().map_or(0., |(table, e)| table.value(0.5 * a + 0.5 * b) / e);
                let hr = if self.es > 0. { self.es * (a + b) * (a * a + b * b) } else { 0. };
                if self.layer.is_some() && !(hc > 0. && hc.is_finite()) {
                    return Err(Error::Invalid(format!("thermal coupling `{}`: layer conductance outside numeric range", self.name)));
                }
                let jump = a - b;
                let w = point.weight;
                totals.conduction += w * hc * jump;
                totals.radiation += w * hr * jump;
                totals.h_cond += w * hc / self.area;
                totals.h_rad += w * hr / self.area;
                if let Some(target) = assembly.as_mut() {
                    // Picard for lambda. For radiation the exact two-sided Jacobian
                    // is asymmetric. Bound both slopes by 4 es max(A,B)^3 (the
                    // derivative of es T^4); use that symmetric conductance only
                    // in the correction. The residual always uses the exact flux.
                    let slope = if self.es > 0. { hc + 4. * self.es * a.max(b).powi(3) } else { hc };
                    for ((node, ni), row) in block.nodes.iter().zip(point.trace).zip(matrix.chunks_exact_mut(n)) {
                        if let Some(r) = target.loss.get_mut(*node) {
                            *r += w * ni * (hc + hr) * jump;
                        }
                        if let Some((_, _, scale, jt)) = target.tangent.as_mut() {
                            if let Some(j) = jt.get_mut(*node) {
                                *j += w * ni * slope * jump;
                            }
                            for (v, nj) in row.iter_mut().zip(point.trace) {
                                *v += *scale * w * slope * (ni * nj);
                            }
                        }
                    }
                }
            }
            if let Some((matrix_out, layout, _, _)) = assembly.as_mut().and_then(|a| a.tangent.as_mut()) {
                let data = matrix.get(..n * n).ok_or_else(|| Error::Internal("thermal interface matrix".into()))?;
                if data.iter().any(|v| !v.is_finite()) {
                    return Err(Error::Invalid(format!("thermal coupling `{}`: non-finite conductance", self.name)));
                }
                add_block(matrix_out, layout, &block.nodes, DofSet::TEMPERATURE, data)?;
            }
        }
        if !totals.is_finite() {
            return Err(Error::Invalid(format!("thermal coupling `{}`: non-finite heat transfer", self.name)));
        }
        Ok(totals)
    }

    pub fn flow(&self, t: &[f64]) -> Result<InterfaceFlow> {
        let mut power = 0.0;
        for block in &self.blocks {
            let at = |i: &usize| t.get(*i).copied().ok_or_else(|| Error::Internal("thermal interface node".into()));
            // The common constant mode cancels exactly, including for large h.
            let origin = block.nodes.first().map(at).transpose()?.unwrap_or_default();
            for (n, w) in block.nodes.iter().zip(&block.weights) {
                power += w * (at(n)? - origin);
            }
        }
        let components = if self.nonlinear() {
            let mut terms = self.exchange(t, None)?;
            terms.conduction += power;
            power = terms.conduction + terms.radiation;
            Some(terms)
        } else {
            None
        };
        if !power.is_finite() {
            return Err(Error::Invalid(format!("thermal coupling `{}`: non-finite power", self.name)));
        }
        Ok(InterfaceFlow {
            name: self.name.clone(),
            radiative_coupling: self.radiative_coupling.clone(),
            surface_a: self.surface_a.clone(),
            surface_b: self.surface_b.clone(),
            area: self.area,
            power,
            components,
        })
    }
}

struct Face {
    nodes: Vec<usize>,
    x: Vec<Vec3>,
    area: f64,
    covered: f64,
}

// Relative geometric comparisons retain half the significand digits (√ε).
fn tolerance() -> f64 {
    f64::EPSILON.sqrt()
}

fn surface(model: &Model, resolved: &Resolved, mesh: &HeatMesh, owner: &str, set: &str) -> Result<Vec<Face>> {
    let mut faces = Vec::new();
    for f in tie_faces(model, resolved, mesh, owner, set)? {
        let x: Vec<_> = f.nodes.iter().filter_map(|n| mesh.xyz.get(*n).copied()).collect();
        faces.push(face(f.nodes, x, owner, set)?);
    }
    Ok(faces)
}

fn face(nodes: Vec<usize>, x: Vec<Vec3>, owner: &str, set: &str) -> Result<Face> {
    if !matches!(nodes.len(), 3 | 4) || nodes.len() != x.len() {
        return Err(Error::NotSupported(format!("{owner}: choose linear triangle or quadrilateral faces in `{set}`")));
    }
    let area = area_vector(&x).map_or(0.0, norm);
    if !(area > 0.0 && area.is_finite()) {
        return Err(Error::Invalid(format!("{owner}: invalid face in `{set}`")));
    }
    Ok(Face { nodes, x, area, covered: 0.0 })
}

fn plane(faces: &[Face], owner: &str) -> Result<(Vec3, Vec3)> {
    let first = faces.first().ok_or_else(|| Error::Invalid(format!("{owner}: empty surface")))?;
    let normal = area_vector(&first.x).and_then(unit).ok_or_else(|| Error::Invalid(format!("{owner}: invalid normal")))?;
    let origin = first.x.first().copied().ok_or_else(|| Error::Internal("empty face".into()))?;
    for f in faces {
        let n = area_vector(&f.x).and_then(unit);
        if n.is_none_or(|v| norm(sub(v, normal)) > tolerance())
            || f.x.iter().any(|p| dot(sub(*p, origin), normal).abs() > tolerance() * f.area.sqrt())
        {
            return Err(Error::Invalid(format!("{owner}: choose coplanar faces with consistent outward normals")));
        }
    }
    Ok((origin, normal))
}

/// Normal distance in metres, available before assigning sections or materials.
/// The solve additionally integrates the overlap and checks full coverage.
pub fn geometric_gap(model: &Model, surface_a: &str, surface_b: &str) -> Result<f64> {
    let owner = "thermal coupling";
    let read = |set: &str| -> Result<Vec<Face>> {
        let resolved = model.resolve_set(set).map_err(|e| Error::Invalid(e.to_string()))?;
        let mut faces = Vec::new();
        for fc in resolved.faces {
            fieldcraft_model::progress::check()?;
            if !model.element(fc.element).is_some_and(|e| e.kind.dimension() == 3) {
                return Err(Error::Invalid(format!("{owner}: choose solid faces in `{set}`")));
            }
            let labels = model.face_nodes(fc).ok_or_else(|| Error::Invalid(format!("{owner}: missing face in `{set}`")))?;
            let x = labels.iter().filter_map(|l| model.node(*l).map(|n| n.xyz)).collect();
            faces.push(face(labels.into_iter().map(|l| l as usize).collect(), x, owner, set)?);
        }
        Ok(faces)
    };
    separation(&read(surface_a)?, &read(surface_b)?, owner).map(|(_, gap, _)| gap)
}

// Project the vector between plane origins onto the first unit normal.
// Both the editor and the integrator use the undeformed coordinates.
fn separation(a: &[Face], b: &[Face], owner: &str) -> Result<(Vec3, f64, f64)> {
    let (oa, normal) = plane(a, owner)?;
    let (ob, other) = plane(b, owner)?;
    let gap = dot(sub(ob, oa), normal);
    let length = a.iter().chain(b).map(|f| f.area.sqrt()).fold(0.0, f64::max);
    let eps = tolerance() * length;
    if !gap.is_finite() || norm(sub(normal, scale(other, -1.0))) > tolerance() || gap < -eps {
        return Err(Error::Invalid(format!("{owner}: surfaces must face each other")));
    }
    let slots: BTreeSet<_> = a.iter().flat_map(|f| f.nodes.iter().copied()).collect();
    if b.iter().flat_map(|f| &f.nodes).any(|i| slots.contains(i)) {
        return Err(Error::Invalid(format!("{owner}: surfaces share nodes and need independent temperatures")));
    }
    // Discard round-off from projecting two coincident, possibly tilted planes.
    Ok((normal, if gap <= f64::EPSILON * length { 0. } else { gap }, eps))
}

fn grid(faces: &[Face]) -> Grid {
    let boxes: Vec<_> = faces.iter().map(|f| bounds(&f.x, 0.0)).collect();
    Grid::new(&boxes, crate::tie::GRID_CELLS_PER_FACE * boxes.len() + 64)
}

fn debit(remaining: &mut usize, cost: usize) -> Result<()> {
    *remaining = remaining.checked_sub(cost).ok_or_else(|| Error::Limit("thermal interface work exceeds the solver entry limit".into()))?;
    Ok(())
}

fn unique(faces: &[Face], grid: &Grid, owner: &str, work: &mut usize) -> Result<()> {
    let mut hits = Vec::new();
    for (i, f) in faces.iter().enumerate() {
        fieldcraft_model::progress::check()?;
        grid.candidates_in(&bounds(&f.x, 0.0), &mut hits);
        debit(work, hits.len())?;
        for other in hits.iter().map(|j| *j as usize).filter(|j| *j < i).filter_map(|j| faces.get(j)) {
            let mut overlap = 0.0;
            integrate_faces(&f.x, &other.x, |p| overlap += p.weight);
            if overlap > tolerance() * f.area.min(other.area) {
                return Err(Error::Invalid(format!("{owner}: overlapping faces on the same side")));
            }
        }
    }
    Ok(())
}

fn pair(a: &Face, b: &Face, h: f64, nonlinear: bool) -> Result<(f64, Block)> {
    let (na, nb) = (a.nodes.len(), b.nodes.len());
    let n = na + nb;
    let mut area = 0.0;
    let mut matrix = vec![0.0; n * n];
    let mut weights = vec![0.0; n];
    let mut samples = Vec::new();
    integrate_faces(&a.x, &b.x, |p| {
        area += p.weight;
        let trace = || p.secondary.iter().take(na).copied().chain(p.main.iter().take(nb).map(|v| -v));
        if nonlinear {
            let mut shape = [0.; 8];
            for (v, ni) in shape.iter_mut().zip(trace()) {
                *v = ni;
            }
            samples.push(Sample { weight: p.weight, trace: shape });
        }
        for ((w, row), ni) in weights.iter_mut().zip(matrix.chunks_exact_mut(n)).zip(trace()) {
            *w += p.weight * h * ni;
            for (v, nj) in row.iter_mut().zip(trace()) {
                *v += p.weight * h * (ni * nj);
            }
        }
    })
    .ok_or_else(|| Error::Invalid("invalid thermal interface projection".into()))?;
    if !area.is_finite() || matrix.iter().chain(&weights).any(|x| !x.is_finite()) {
        return Err(Error::Invalid("non-finite thermal interface integral".into()));
    }
    let nodes = a.nodes.iter().chain(&b.nodes).copied().collect();
    Ok((area, Block { nodes, matrix, weights, split: na, samples }))
}

pub(super) fn build(model: &Model, resolved: &Resolved, mesh: &HeatMesh, limits: &Limits) -> Result<Vec<Interface>> {
    let mut result = Vec::new();
    if model.thermal_couplings().is_empty() {
        return Ok(result);
    }
    let mut work = limits.max_factor_entries;
    let mut entries = limits.max_result_values;
    let mut used = BTreeSet::new();
    let faces = |name: &str| resolved.sets.get(name).into_iter().flat_map(|s| s.faces.iter().copied());
    for tie in model.ties().values() {
        used.extend(faces(&tie.main));
        used.extend(faces(&tie.secondary));
    }
    // Pair one object of each kind by the unordered set names. Both laws then
    // share quadrature, coverage checks and one signed total. Different pairs
    // still cannot reuse faces, including aliases and partially overlapping sets.
    let mut objects = BTreeMap::new();
    for (name, c) in model.thermal_couplings() {
        let (a, b) = (&c.surface_a, &c.surface_b);
        let key = (a.min(b), a.max(b), c.is_radiative());
        if let Some((other, _)) = objects.insert(key, (name, c)) {
            return Err(Error::Invalid(format!("thermal coupling `{name}`: pair already belongs to `{other}` for this mechanism")));
        }
    }
    for (name, c) in model.thermal_couplings() {
        let (a, b) = (&c.surface_a, &c.surface_b);
        let parallel = objects.get(&(a.min(b), a.max(b), !c.is_radiative())).copied();
        if c.is_radiative() && parallel.is_some() {
            continue;
        }
        let radiation = parallel.map_or(c, |(_, r)| r);
        let owner = format!("thermal coupling `{name}`");
        for face in faces(&c.surface_a).chain(faces(&c.surface_b)) {
            if !used.insert(face) {
                return Err(Error::Invalid(format!("{owner}: a face already belongs to a tie or thermal coupling")));
            }
        }
        let mut a = surface(model, resolved, mesh, &owner, &c.surface_a)?;
        let mut b = surface(model, resolved, mesh, &owner, &c.surface_b)?;
        let (normal, gap, eps) = separation(&a, &b, &owner)?;
        let thickness = if c.from_geometry {
            if gap == 0. {
                return Err(Error::Invalid(format!("{owner}: zero geometric gap. Enter a positive layer thickness or use direct conductance.")));
            }
            Some(gap)
        } else {
            c.thickness
        };
        let index = grid(&b);
        unique(&a, &grid(&a), &owner, &mut work)?;
        unique(&b, &index, &owner, &mut work)?;
        let mut candidates = Vec::new();
        let constant = c.conductance.or_else(|| c.conductivity.zip(thickness).map(|(k, e)| k / e)).unwrap_or_default();
        let layer = c
            .conductivity_table
            .as_ref()
            .zip(thickness)
            .map(|(key, e)| {
                model
                    .conductivity_tables()
                    .get(key)
                    .cloned()
                    .map(|table| (table, e))
                    .ok_or_else(|| Error::Invalid(format!("{owner}: missing conductivity table `{key}`")))
            })
            .transpose()?;
        let es =
            radiation.emissivity_a.zip(radiation.emissivity_b).and_then(|(a, b)| ThermalCoupling::effective_emissivity(a, b)).unwrap_or_default()
                * STEFAN_BOLTZMANN;
        if !constant.is_finite() || c.conductivity.is_some() && constant == 0. || radiation.is_radiative() && es == 0. {
            return Err(Error::Invalid(format!("{owner}: conductance outside numeric range")));
        }
        let mut interface = Interface {
            name: name.clone(),
            radiative_coupling: parallel.map(|(n, _)| n.clone()),
            surface_a: c.surface_a.clone(),
            surface_b: c.surface_b.clone(),
            area: 0.0,
            constant,
            layer,
            es,
            blocks: Vec::new(),
        };
        for left in &mut a {
            fieldcraft_model::progress::check()?;
            let projected: Vec<_> = left.x.iter().map(|x| fieldcraft_fem::frame::add(*x, scale(normal, gap))).collect();
            index.candidates_in(&bounds(&projected, eps), &mut candidates);
            debit(&mut work, candidates.len())?;
            for &j in &candidates {
                let Some(right) = b.get_mut(j as usize) else { continue };
                let (area, block) = pair(left, right, constant, interface.nonlinear())?;
                if area > 0.0 {
                    debit(&mut entries, block.matrix.len())?;
                    debit(&mut entries, block.samples.len() * 9)?;
                    interface.area += area;
                    left.covered += area;
                    right.covered += area;
                    interface.blocks.push(block);
                }
            }
        }
        for f in a.iter().chain(&b) {
            if (f.covered - f.area).abs() > tolerance() * f.area {
                return Err(Error::Invalid(format!("{owner}: incomplete or multiple coverage of a face ({:.6}%)", 100.0 * f.covered / f.area)));
            }
        }
        result.push(interface);
    }
    Ok(result)
}
