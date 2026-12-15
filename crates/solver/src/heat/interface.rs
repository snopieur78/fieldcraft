//! Plane thermal interfaces. The weak contribution of q = h(T_A - T_B)
//! entering B and leaving A is ∫ h bᵀ b dA with b = [N_A, -N_B]
//! (Galerkin boundary term, Hughes, The Finite Element Method, ch. 2).
//! Integrate both traces on one overlap (Puso & Laursen 2004, §3,
//! as in fieldcraft_fem::mortar). No constraint rows or multiplier basis.
//! All faces on each side must lie in one plane. Check coverage per face
//! and disallow self-overlap so holes cannot be masked by duplicate areas.
use super::{HeatMesh, InterfaceFlow, tie_faces};
use crate::{Error, Limits, Result};
use fieldcraft_fem::contact::{Grid, bounds};
use fieldcraft_fem::frame::{Vec3, dot, norm, scale, sub, unit};
use fieldcraft_fem::mortar::{area_vector, integrate_faces};
use fieldcraft_model::{Model, Resolved};
use std::collections::BTreeSet;

#[derive(Debug, Clone)]
pub(super) struct Interface {
    name: String,
    surface_a: String,
    surface_b: String,
    area: f64,
    pub blocks: Vec<Block>,
}

#[derive(Debug, Clone)]
pub(super) struct Block {
    pub nodes: Vec<usize>,
    pub matrix: Vec<f64>,
    // The integral of h b, for the power from A to B.
    weights: Vec<f64>,
}

impl Interface {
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
        if !power.is_finite() {
            return Err(Error::Invalid(format!("thermal coupling `{}`: non-finite power", self.name)));
        }
        Ok(InterfaceFlow { name: self.name.clone(), surface_a: self.surface_a.clone(), surface_b: self.surface_b.clone(), area: self.area, power })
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
        if !matches!(f.nodes.len(), 3 | 4) {
            return Err(Error::NotSupported(format!("{owner}: choose linear triangle or quadrilateral faces in `{set}`")));
        }
        let x: Vec<_> = f.nodes.iter().filter_map(|n| mesh.xyz.get(*n).copied()).collect();
        let area = area_vector(&x).map_or(0.0, norm);
        if !(area > 0.0 && area.is_finite()) {
            return Err(Error::Invalid(format!("{owner}: invalid face in `{set}`")));
        }
        faces.push(Face { nodes: f.nodes, x, area, covered: 0.0 });
    }
    Ok(faces)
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

fn pair(a: &Face, b: &Face, h: f64) -> Result<(f64, Block)> {
    let (na, nb) = (a.nodes.len(), b.nodes.len());
    let n = na + nb;
    let mut area = 0.0;
    let mut matrix = vec![0.0; n * n];
    let mut weights = vec![0.0; n];
    integrate_faces(&a.x, &b.x, |p| {
        area += p.weight;
        let trace = || p.secondary.iter().take(na).copied().chain(p.main.iter().take(nb).map(|v| -v));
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
    Ok((area, Block { nodes, matrix, weights }))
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
    for (name, c) in model.thermal_couplings() {
        let owner = format!("thermal coupling `{name}`");
        for face in faces(&c.surface_a).chain(faces(&c.surface_b)) {
            if !used.insert(face) {
                return Err(Error::Invalid(format!("{owner}: a face already belongs to a tie or thermal coupling")));
            }
        }
        let mut a = surface(model, resolved, mesh, &owner, &c.surface_a)?;
        let mut b = surface(model, resolved, mesh, &owner, &c.surface_b)?;
        let (oa, normal) = plane(&a, &owner)?;
        let (ob, other) = plane(&b, &owner)?;
        let gap = dot(sub(ob, oa), normal);
        let length = a.iter().chain(&b).map(|f| f.area.sqrt()).fold(0.0, f64::max);
        let eps = tolerance() * length;
        if norm(sub(normal, scale(other, -1.0))) > tolerance() || gap < -eps || gap > c.max_gap + eps {
            return Err(Error::Invalid(format!("{owner}: surfaces must face each other within the maximum gap")));
        }
        let slots: BTreeSet<_> = a.iter().flat_map(|f| f.nodes.iter().copied()).collect();
        if b.iter().flat_map(|f| &f.nodes).any(|i| slots.contains(i)) {
            return Err(Error::Invalid(format!("{owner}: surfaces share nodes and need independent temperatures")));
        }
        let index = grid(&b);
        unique(&a, &grid(&a), &owner, &mut work)?;
        unique(&b, &index, &owner, &mut work)?;
        let mut candidates = Vec::new();
        let mut interface =
            Interface { name: name.clone(), surface_a: c.surface_a.clone(), surface_b: c.surface_b.clone(), area: 0.0, blocks: Vec::new() };
        for left in &mut a {
            fieldcraft_model::progress::check()?;
            let projected: Vec<_> = left.x.iter().map(|x| fieldcraft_fem::frame::add(*x, scale(normal, gap))).collect();
            index.candidates_in(&bounds(&projected, eps), &mut candidates);
            debit(&mut work, candidates.len())?;
            for &j in &candidates {
                let Some(right) = b.get_mut(j as usize) else { continue };
                let (area, block) = pair(left, right, c.conductance)?;
                if area > 0.0 {
                    debit(&mut entries, block.matrix.len())?;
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
