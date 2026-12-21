//! Use explicitly selected faces as-is. Solid groups contribute the skin of
//! their elements in the complete mesh, never cuts through a shared element
//! face. Work on all wall groups together so that an internal obstacle sees
//! the containing walls, including those from an explicit face group.
use super::geometry::{Polygon, exterior};
use crate::{Error, Result};
use fieldcraft_fem::frame::{add, scale, sub};
use fieldcraft_model::{ElementFace, Model, ResolvedSet};
use std::collections::BTreeMap;

// Screen input before building the temporary seam graph and BVH.
const MAX_CANDIDATES: usize = 1 << 18;

/// The same faces as the solver, for highlighting the current selection.
/// No heat step, material, view factors or linear system needed.
pub fn group_faces(model: &Model, names: &[String]) -> Result<Vec<Vec<ElementFace>>> {
    if names.len() > fieldcraft_model::enclosure::MAX_GROUPS {
        return Err(Error::Limit("too many enclosure groups".into()));
    }
    let sets = names.iter().map(|name| model.resolve_set(name)).collect::<fieldcraft_model::Result<Vec<_>>>()?;
    resolve(model, &names.iter().map(String::as_str).zip(&sets).collect::<Vec<_>>(), &mut None)
}

pub(super) fn resolve(model: &Model, sets: &[(&str, &ResolvedSet)], skin: &mut Option<Vec<ElementFace>>) -> Result<Vec<Vec<ElementFace>>> {
    let mut count = 0usize;
    for &(_, set) in sets {
        count = count.saturating_add(set.faces.len());
        if count > MAX_CANDIDATES {
            return Err(Error::Limit("too many enclosure face candidates".into()));
        }
    }
    // "Include parent elements" makes a surface group usable for volume
    // loads too. Its explicit faces always win over the parent elements.
    let mut owners = BTreeMap::new();
    for (group, &(name, set)) in sets.iter().enumerate() {
        if model.set(name).is_some_and(|s| !s.faces.is_empty()) {
            continue;
        }
        for &element in &set.elements {
            if owners.insert(element, group).is_some() {
                return Err(Error::Invalid(format!("element {element} occurs in multiple enclosure groups")));
            }
        }
    }
    if owners.is_empty() {
        return Ok(sets.iter().map(|(_, s)| s.faces.clone()).collect());
    }
    let mut candidates = Vec::new();
    for &face in skin.get_or_insert_with(|| model.exterior_faces()).iter() {
        if let Some(&group) = owners.get(&face.element) {
            if candidates.len() >= MAX_CANDIDATES {
                return Err(Error::Limit("too many enclosure face candidates".into()));
            }
            candidates.push((group, face, true));
        }
    }
    // A named body may also resolve to tagged faces of its own elements.
    // Include these only once, with the same automatic skin rules.
    for (group, &(_, set)) in sets.iter().enumerate() {
        for &face in &set.faces {
            if owners.get(&face.element) != Some(&group) {
                if candidates.len() >= MAX_CANDIDATES {
                    return Err(Error::Limit("too many enclosure face candidates".into()));
                }
                candidates.push((group, face, false));
            }
        }
    }
    let mut origin = None;
    let mut polygons = Vec::with_capacity(candidates.len());
    let mut auto = Vec::with_capacity(candidates.len());
    for &(_, face, from_solid) in &candidates {
        polygons.push(polygon(model, face, &mut origin)?);
        auto.push(from_solid);
    }
    let outside = exterior(&polygons, &auto)?;
    let mut result = vec![Vec::new(); sets.len()];
    for ((group, face, _), discard) in candidates.into_iter().zip(outside) {
        if !discard {
            result[group].push(face)
        }
    }
    for faces in &mut result {
        faces.sort_unstable()
    }
    Ok(result)
}

pub(super) fn polygon(model: &Model, face: ElementFace, origin: &mut Option<[f64; 3]>) -> Result<Polygon> {
    let invalid = || Error::Invalid(format!("Select a solid surface. Check element {} face {}", face.element, face.face));
    let element = model.element(face.element).ok_or_else(invalid)?;
    let labels = model.face_nodes(face).ok_or_else(invalid)?;
    if element.kind.dimension() != 3 || element.nodes.is_empty() {
        return Err(invalid());
    }
    let mut point = |label: &u32| -> Result<_> {
        let x = model.node(*label).ok_or_else(invalid)?.xyz;
        Ok(sub(x, *origin.get_or_insert(x)))
    };
    let xyz = labels.iter().map(&mut point).collect::<Result<Vec<_>>>()?;
    let mut sum = [0.; 3];
    for n in &element.nodes {
        sum = add(sum, point(n)?)
    }
    Polygon::new(xyz, scale(sum, 1. / element.nodes.len() as f64))
}

/// The unit normal is always directed out of the parent solid.
pub struct FaceNormal {
    pub face: ElementFace,
    pub center: [f64; 3],
    pub direction: [f64; 3],
    pub tangent: [f64; 3],
    pub area: f64,
    pub sees_front: bool,
}

/// Preview data in model coordinates. A rim without a kind is still open.
pub struct Rim {
    pub number: Option<usize>,
    pub points: Vec<[f64; 3]>,
    pub kind: Option<fieldcraft_model::enclosure::BoundaryKind>,
}

pub struct Inspection {
    pub rims: Vec<Rim>,
    pub normals: Vec<FaceNormal>,
    pub issue: Option<String>,
}

/// Inspect the selected surface before any material, step or enclosure is
/// created. Check orientation locally, since fins can face away from the
/// centre of a concave enclosure. This does not compute view factors.
pub fn inspect(model: &Model, names: &[String]) -> Result<Inspection> {
    inspect_with(model, names, &[])
}
pub fn inspect_with(model: &Model, names: &[String], rules: &[fieldcraft_model::enclosure::Closure]) -> Result<Inspection> {
    let lists = group_faces(model, names)?;
    if let Some((name, _)) = names.iter().zip(&lists).find(|(_, s)| s.is_empty()) {
        return Err(Error::Invalid(format!("No cavity faces in group `{name}`. Select the inner faces of the walls.")));
    }
    let mut origin = None;
    let faces: Vec<_> = lists.into_iter().flatten().collect();
    let mut polygons = faces.iter().map(|&face| polygon(model, face, &mut origin)).collect::<Result<Vec<_>>>()?;
    let base = origin.ok_or_else(|| Error::Invalid("Select a surface group".into()))?;
    let mut rims = vec![];
    let world = |points: Vec<[f64; 3]>| points.into_iter().map(|p| add(p, base)).collect();
    let mut issue = None;
    if !rules.is_empty() {
        match super::caps::make(model, base, &polygons, rules) {
            Ok(caps) => {
                for cap in caps {
                    rims.push(Rim { number: cap.rim, points: world(cap.points), kind: Some(rules[cap.rule].kind) });
                    polygons.extend(cap.facets)
                }
            }
            Err(e) => issue = Some(e.to_string()),
        }
    }
    if rims.is_empty()
        && let Ok(found) = super::caps::detect(&polygons)
    {
        for (i, points) in found.into_iter().enumerate() {
            rims.push(Rim { number: Some(i + 1), points: world(points), kind: None })
        }
        if issue.is_none() && !rims.is_empty() {
            issue = Some(format!("{} open rim(s). Add a virtual boundary or check for missing walls.", rims.len()))
        }
    }
    if issue.is_none() {
        issue = super::closed(&polygons).err().map(|e| e.to_string());
    }
    let tree = super::Tree::new(&polygons, &mut (0..polygons.len()).collect::<Vec<_>>());
    let fallback = super::samples(1);
    let mut normals = Vec::with_capacity(faces.len());
    for (i, (face, p)) in faces.into_iter().zip(&polygons).enumerate() {
        if i.is_multiple_of(256) {
            fieldcraft_model::progress::check()?
        }
        let sees_front = tree.sees_front(&polygons, i, &fallback[0]);
        if !sees_front && issue.is_none() {
            issue = Some(format!("Check element {} face {}. Its normal points outside or towards a back face.", face.element, face.face));
        }
        normals.push(FaceNormal { face, center: add(base, p.center), direction: p.n, tangent: p.u, area: p.area, sees_front });
    }
    Ok(Inspection { normals, issue, rims })
}
