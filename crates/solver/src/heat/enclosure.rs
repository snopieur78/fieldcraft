//! Fixed, opaque, diffuse-gray enclosures. Lienhard & Lienhard, A Heat
//! Transfer Textbook, 3rd ed., §10.4. One uniform radiosity per linear
//! face. Groups assign properties, never an isothermal constraint.
//! Geometry is traced once per step. The sparse exchange graph stays
//! separate from the structural pattern of the thermal Cholesky factor.
mod geometry;
mod groups;
use super::{HeatMesh, RADIATION_TOLERANCE, face_weights, interface::Assembly, solid_faces};
use crate::{Error, Limits, Result, sparse::add_block};
use fieldcraft_fem::{
    DofSet,
    frame::{add, scale, sub},
};
use fieldcraft_model::{Load, Model, Resolved, STEFAN_BOLTZMANN, Step, progress};
use geometry::{Polygon, Tree, closed, samples};
pub use groups::{FaceNormal, Inspection, group_faces, inspect};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone)]
struct Patch {
    nodes: Vec<(usize, f64)>,
    area: f64,
    eps: f64,
    group: usize,
}
#[derive(Debug, Clone)]
struct Link {
    a: usize,
    b: usize,
    w: f64,
}
#[derive(Debug, Clone)]
pub(super) struct BoxExchange {
    name: String,
    groups: Vec<String>,
    patches: Vec<Patch>,
    links: Vec<Link>,
    raw_error: f64,
}

/// Positive power leaves the solid and enters the enclosure.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct WallFlow {
    pub enclosure: String,
    pub group: String,
    pub area: f64,
    pub power: f64,
    /// For a single group, sum of net losses on the faces losing heat (W).
    /// The group's signed total is zero even when it transfers considerable heat.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub internal_transfer: Option<f64>,
    /// Largest relative area defect after reciprocity, before balancing.
    pub raw_error: f64,
}

// Independent ceilings on total ray work and retained undirected links
// across a step. Never allocate a patch-by-patch square matrix.
struct Budget {
    rays: usize,
    links: usize,
}
impl Budget {
    fn new(limits: &Limits) -> Self {
        Self { rays: limits.max_factor_entries.min(1 << 26), links: (limits.max_result_values / 3).min(1 << 20) }
    }
}

fn trace(p: &[Polygon], count: usize, budget: &mut Budget) -> Result<(Vec<Link>, f64)> {
    closed(p)?;
    let tree = Tree::new(p, &mut (0..p.len()).collect::<Vec<_>>());
    let samples = samples(count);
    let mut pairs = BTreeMap::new();
    progress::stage("Enclosure view factors", Some(p.len() as f64), "");
    // Batches cap temporary hit buffers even with very many workers.
    for begin in (0..p.len()).step_by(32) {
        progress::check()?;
        let rows = fieldcraft_parallel::map(32.min(p.len() - begin), |i| tree.row(p, begin + i, &samples));
        for (i, row) in rows.into_iter().enumerate() {
            let a = i + begin;
            for (b, hits) in row? {
                let key = (a.min(b), a.max(b));
                let entry = pairs.entry(key);
                if matches!(entry, std::collections::btree_map::Entry::Vacant(_)) {
                    budget.links =
                        budget.links.checked_sub(1).ok_or_else(|| Error::Limit("too many enclosure exchanges. Reduce the face count".into()))?;
                }
                *entry.or_insert(0.) += 0.5 * p[a].area * (hits as f64 / count as f64);
            }
        }
        progress::count((begin + 32).min(p.len()) as f64);
    }
    let mut links: Vec<_> = pairs.into_iter().map(|((a, b), w)| Link { a, b, w }).collect();
    // Symmetric diagonal scaling (Knight, Ruiz & Uçar, 2014), applied
    // to W_ij = (Ai Fij + Aj Fji)/2 with prescribed sums Ai.
    let mut sums = vec![0.; p.len()];
    let mut raw_error = 0.;
    for k in 0..512 {
        progress::check()?;
        sums.fill(0.);
        for e in &links {
            sums[e.a] += e.w;
            sums[e.b] += e.w
        }
        let mut defect = 0_f64;
        for (v, f) in sums.iter_mut().zip(p) {
            let ratio = *v / f.area;
            if !(ratio.is_finite() && ratio > 0.) {
                return Err(Error::Invalid("invalid enclosure exchange area".into()));
            }
            defect = defect.max((ratio - 1.).abs());
            *v = 1. / ratio.sqrt();
        }
        if k == 0 {
            raw_error = defect
        }
        if defect <= RADIATION_TOLERANCE * 0.01 {
            return Ok((links, raw_error));
        }
        for e in &mut links {
            e.w *= sums[e.a] * sums[e.b]
        }
    }
    Err(Error::Invalid("view factors failed to balance. Check enclosure geometry or increase rays per face".into()))
}

pub(super) fn build(model: &Model, resolved: &Resolved, mesh: &HeatMesh, step: &Step, limits: &Limits) -> Result<Vec<BoxExchange>> {
    if model.radiative_enclosures().is_empty() {
        return Ok(vec![]);
    }
    let mut budget = Budget::new(limits);
    let mut used = BTreeSet::new();
    let faces = |s: &str| resolved.sets.get(s).into_iter().flat_map(|x| x.faces.iter().copied());
    for c in model.thermal_couplings().values() {
        used.extend(faces(&c.surface_a));
        used.extend(faces(&c.surface_b))
    }
    for t in model.ties().values() {
        used.extend(faces(&t.main));
        used.extend(faces(&t.secondary))
    }
    for load in step.loads.iter().filter_map(|n| model.load(n)) {
        if matches!(load, Load::Radiation { .. })
            && let Some(s) = load.set()
        {
            used.extend(faces(s))
        }
    }
    let mut out = Vec::new();
    let mut skin = None;
    for (name, c) in model.radiative_enclosures() {
        let owner = format!("radiative enclosure `{name}`");
        let mut patches = vec![];
        let mut polygons = vec![];
        let mut origin = None;
        let regions = c
            .surfaces
            .iter()
            .map(|s| {
                resolved
                    .sets
                    .get(&s.set)
                    .map(|set| (s.set.as_str(), set))
                    .ok_or_else(|| Error::Invalid(format!("{owner}: missing group `{}`", s.set)))
            })
            .collect::<Result<Vec<_>>>()?;
        let lists = groups::resolve(model, &regions, &mut skin)?;
        for (group, (s, list)) in c.surfaces.iter().zip(lists).enumerate() {
            let n = list.len();
            if n == 0 {
                return Err(Error::Invalid(format!("{owner}: no cavity faces in `{}`", s.set)));
            }
            budget.rays = budget
                .rays
                .checked_sub(n.saturating_mul(c.rays_per_face))
                .ok_or_else(|| Error::Limit(format!("{owner}: ray budget exceeded. Reduce rays per face or face count")))?;
            let tied = solid_faces(model, mesh, &owner, &list)?;
            for (f, face) in list.into_iter().zip(tied) {
                if !used.insert(f) {
                    return Err(Error::Invalid(format!(
                        "{owner}: element {} face {} already used by another surface, radiation load, tie or coupling",
                        f.element, f.face
                    )));
                }
                let el = mesh.element(f.element).ok_or_else(|| Error::Invalid(format!("{owner}: unknown solid")))?;
                let base = *origin.get_or_insert_with(|| el.xyz.first().copied().unwrap_or_default());
                let center = scale(el.xyz.iter().map(|x| sub(*x, base)).fold([0.; 3], add), 1. / el.xyz.len() as f64);
                let xyz: Vec<_> = face.nodes.iter().map(|&i| sub(mesh.xyz[i], base)).collect();
                let poly = Polygon::new(xyz.clone(), center)?;
                let w = face_weights(&xyz).map_err(|e| Error::element(f.element, e))?;
                let nodes = face.nodes.into_iter().zip(w).collect();
                patches.push(Patch { nodes, area: poly.area, eps: s.emissivity, group });
                polygons.push(poly);
            }
        }
        let (links, raw_error) = trace(&polygons, c.rays_per_face, &mut budget).map_err(|e| match e {
            Error::Invalid(s) => Error::Invalid(format!("{owner}: {s}")),
            other => other,
        })?;
        out.push(BoxExchange { name: name.clone(), groups: c.surfaces.iter().map(|s| s.set.clone()).collect(), patches, links, raw_error });
    }
    Ok(out)
}

fn inner(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
impl BoxExchange {
    pub fn radiation_area(&self) -> f64 {
        self.patches.iter().map(|p| p.area * p.eps * STEFAN_BOLTZMANN).sum()
    }
    fn net(&self, j: &[f64]) -> Vec<f64> {
        let mut q = vec![0.; j.len()];
        for e in &self.links {
            let power = e.w * (j[e.a] - j[e.b]);
            q[e.a] += power;
            q[e.b] -= power;
        }
        q
    }

    // J = E + D x with E = blackbody emissive power and D²=(1-ε)/A.
    // (I-D W D)x = -D (diag(A)-W) E. Symmetric positive definite even
    // with black walls. Matrix-free conjugate gradients (Hestenes & Stiefel,
    // J. Res. NBS 49, 1952). A uniform field gives exactly zero power.
    fn radiosity(&self, e: &[f64]) -> Result<Vec<f64>> {
        let d: Vec<_> = self.patches.iter().map(|p| ((1. - p.eps) / p.area).sqrt()).collect();
        let mut r = self.net(e);
        for (v, s) in r.iter_mut().zip(&d) {
            *v *= -s
        }
        let mut rr = inner(&r, &r);
        if rr == 0. {
            return Ok(e.to_vec());
        }
        let threshold = rr * (RADIATION_TOLERANCE * 0.01).powi(2);
        let mut j = e.to_vec();
        let mut p = r.clone();
        let mut ap = vec![0.; e.len()];
        for _ in 0..1024 {
            progress::check()?;
            ap.copy_from_slice(&p);
            for edge in &self.links {
                let Link { a, b, w } = *edge;
                let v = w * d[a] * d[b];
                ap[a] -= v * p[b];
                ap[b] -= v * p[a];
            }
            let den = inner(&p, &ap);
            if !(den > 0. && den.is_finite() && rr.is_finite()) {
                break;
            }
            let alpha = rr / den;
            for i in 0..j.len() {
                j[i] += d[i] * alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            let next = inner(&r, &r);
            if next <= threshold && j.iter().all(|v| v.is_finite()) {
                return Ok(j);
            }
            for (v, u) in p.iter_mut().zip(&r) {
                *v = *u + next / rr * *v
            }
            rr = next;
        }
        Err(Error::Invalid(format!("enclosure `{}`: radiosity did not converge", self.name)))
    }

    // Lump the face integral using ∫N_i dA. Average T^4, not T. Freeze
    // incident irradiation in the diagonal tangent only. The residual
    // always includes the full multiple-reflection solution.
    fn powers(&self, t: &[f64]) -> Result<(Vec<f64>, Vec<f64>)> {
        let mut emission = Vec::with_capacity(self.patches.len());
        for p in &self.patches {
            let mut mean = 0.;
            for &(i, w) in &p.nodes {
                let temp = t[i];
                if !(temp >= 0. && temp.is_finite()) {
                    return Err(Error::Invalid("enclosure requires absolute temperatures in kelvin".into()));
                }
                mean += w * STEFAN_BOLTZMANN * temp.powi(4);
            }
            emission.push(mean / p.area);
        }
        let power = self.net(&self.radiosity(&emission)?);
        if power.iter().any(|q| !q.is_finite()) {
            return Err(Error::Invalid("non-finite enclosure power".into()));
        }
        Ok((emission, power))
    }

    pub fn exchange(&self, t: &[f64], mut a: Assembly<'_>) -> Result<()> {
        let (emission, power) = self.powers(t)?;
        for (k, p) in self.patches.iter().enumerate() {
            for &(i, w) in &p.nodes {
                let temp = t[i];
                a.loss[i] += w * (power[k] / p.area + p.eps * (STEFAN_BOLTZMANN * temp.powi(4) - emission[k]));
                if let Some((matrix, layout, s, jt)) = a.tangent.as_mut() {
                    let slope = 4. * w * p.eps * STEFAN_BOLTZMANN * temp.powi(3);
                    jt[i] += slope * temp;
                    add_block(matrix, layout, &[i], DofSet::TEMPERATURE, &[*s * slope])?;
                }
            }
        }
        Ok(())
    }
    pub fn flows(&self, t: &[f64]) -> Result<Vec<WallFlow>> {
        let (_, power) = self.powers(t)?;
        let mut walls: Vec<_> = self
            .groups
            .iter()
            .map(|group| WallFlow {
                group: group.clone(),
                enclosure: self.name.clone(),
                area: 0.,
                power: 0.,
                internal_transfer: None,
                raw_error: self.raw_error,
            })
            .collect();
        for (q, p) in power.iter().zip(&self.patches) {
            walls[p.group].area += p.area;
            walls[p.group].power += q;
        }
        if let [wall] = walls.as_mut_slice() {
            wall.internal_transfer = Some(power.iter().copied().filter(|q| *q > 0.).sum());
        }
        Ok(walls)
    }
}

/// Area-averaged direct factors, ordered as the groups in the definition.
/// A group can see itself when it contains mutually visible faces.
#[derive(Debug, serde::Serialize)]
pub struct ViewFactors {
    pub groups: Vec<String>,
    pub factors: Vec<Vec<f64>>,
    pub faces: usize,
    pub links: usize,
    pub raw_error: f64,
}

pub fn view_factors(model: &Model, name: &str, step: Option<&str>, limits: &Limits) -> Result<ViewFactors> {
    if !model.radiative_enclosures().contains_key(name) {
        return Err(Error::Invalid(format!("no radiative enclosure `{name}`")));
    }
    let resolved = model.resolve()?;
    let step = model.select_step(step, |p| matches!(p, fieldcraft_model::Procedure::HeatTransfer { .. }), "heat transfer")?;
    let mesh = HeatMesh::new(model, &resolved, limits.max_dofs)?;
    let b = build(model, &resolved, &mesh, step, limits)?
        .into_iter()
        .find(|b| b.name == name)
        .ok_or_else(|| Error::Internal("missing enclosure".into()))?;
    let n = b.groups.len();
    if n.saturating_mul(n) > limits.max_result_values {
        return Err(Error::Limit("too many group factors".into()));
    }
    let mut areas = vec![0.; n];
    for p in &b.patches {
        areas[p.group] += p.area
    }
    let mut factors = vec![vec![0.; n]; n];
    for e in &b.links {
        let a = b.patches[e.a].group;
        let c = b.patches[e.b].group;
        factors[a][c] += e.w / areas[a];
        factors[c][a] += e.w / areas[c];
    }
    Ok(ViewFactors { groups: b.groups, factors, faces: b.patches.len(), links: b.links.len(), raw_error: b.raw_error })
}

#[cfg(test)]
mod tests;
