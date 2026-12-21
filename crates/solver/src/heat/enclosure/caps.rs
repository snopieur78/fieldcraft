//! Virtual planar faces. Ear clipping (D. Eberly, Triangulation by Ear
//! Clipping, §2, 2002/2024), using the mesh crate's adaptive orientation
//! predicates (Shewchuk, 1997). No welding or new thermal nodes.
//! An aperture is a black surface at the external radiation temperature
//! (ECSS-E-HB-31-01 Part 2A, Holes and Cavities, §1).
use super::geometry::{Polygon, edges, key};
use crate::{Error, Result};
use fieldcraft_fem::frame::{Vec3, add, cross, dot, norm, scale, sub, unit};
use fieldcraft_mesh::predicates::{Point2, Sign, orient2d};
use fieldcraft_model::{
    Model,
    enclosure::{BoundaryKind, Closure, MAX_GROUPS, MAX_RING},
};
use std::collections::{BTreeMap, BTreeSet};

type Key = [u64; 3];
type Seams = BTreeMap<(Key, Key), bool>;
fn invalid(s: &str) -> Error {
    Error::Invalid(format!("enclosure boundary: {s}"))
}

// Store the *missing* directed edges. A third use is non-manifold.
fn insert(seams: &mut Seams, ring: &[Vec3]) -> Result<()> {
    for (a, b) in edges(ring) {
        let (a, b) = (key(a), key(b));
        if let Some(open) = seams.get_mut(&(a, b)) {
            if !*open {
                return Err(invalid("edge used more than twice"));
            }
            *open = false;
        } else if seams.insert((b, a), true).is_some() {
            return Err(invalid("duplicate edge or inconsistent normal"));
        }
    }
    Ok(())
}

fn rings(seams: &Seams) -> Result<Vec<Vec<Vec3>>> {
    let mut next = BTreeMap::new();
    let mut incoming = BTreeSet::new();
    for (&(a, b), &free) in seams {
        if free && (next.insert(a, b).is_some() || !incoming.insert(b)) {
            return Err(invalid("branching rim. Split it with an ordered node polygon"));
        }
    }
    let mut out = Vec::new();
    while let Some(&first) = next.keys().next() {
        if out.len() >= MAX_GROUPS {
            return Err(Error::Limit("too many enclosure openings".into()));
        }
        let mut a = first;
        let mut points = vec![];
        loop {
            if points.len() >= MAX_RING {
                return Err(Error::Limit("more than 4096 edges on an opening".into()));
            }
            points.push(a.map(f64::from_bits));
            a = next.remove(&a).ok_or_else(|| invalid("incomplete rim"))?;
            if a == first {
                break;
            }
        }
        out.push(points)
    }
    // Stable ordering, bottom to top, then Y and X. Equal centres keep
    // the deterministic edge order. Independent of element numbering.
    out.sort_by_cached_key(|r| {
        let c = scale(r.iter().copied().fold([0.; 3], add), 1. / r.len() as f64);
        [c[2], c[1], c[0]].map(|x| {
            let b = x.to_bits();
            if x.is_sign_negative() { !b } else { b ^ (1 << 63) }
        })
    });
    Ok(out)
}

pub(super) struct Cap {
    pub rule: usize,
    pub rim: Option<usize>,
    pub points: Vec<Vec3>,
    pub facets: Vec<Polygon>,
}

fn triangulate(r: &[Vec3], mirror: bool, work: &mut usize) -> Result<Vec<Polygon>> {
    let n = r.len();
    if !(3..=MAX_RING).contains(&n) {
        return Err(invalid("expected 3 to 4096 vertices"));
    }
    if r.iter().map(|&x| key(x)).collect::<BTreeSet<_>>().len() != n {
        return Err(invalid("repeated vertex"));
    }
    let a = r[0];
    let length = r.iter().map(|&b| norm(sub(b, a))).fold(0., f64::max);
    let normal = unit(edges(r).map(|(b, c)| cross(sub(b, a), sub(c, a))).fold([0.; 3], add)).ok_or_else(|| invalid("degenerate contour"))?;
    if !length.is_finite() || r.iter().any(|&b| dot(sub(b, a), normal).abs() > length * f64::EPSILON.sqrt()) {
        return Err(invalid("non-planar rim. Split the opening into planar polygons using ordered nodes"));
    }
    // Drop the dominant coordinate, preserving the original edge vertices.
    let mut k = 0;
    for j in 1..3 {
        if normal[j].abs() > normal[k].abs() {
            k = j
        }
    }
    let axis = if normal[k] > 0. { [1, 2] } else { [2, 1] };
    let pts = r
        .iter()
        .map(|x| Point2::new(x[(k + axis[0]) % 3], x[(k + axis[1]) % 3]).map_err(|_| invalid("coordinates out of range")))
        .collect::<Result<Vec<_>>>()?;
    let turn = |i: usize, j: usize, l: usize| orient2d(&pts[i], &pts[j], &pts[l]);
    let budget = || Error::Limit("too much work triangulating openings. Split the contour".into());
    *work = work.checked_sub(n * n).ok_or_else(budget)?;
    // Reject crossing and overlapping non-adjacent segments.
    let same = |u: Sign, v: Sign| u == v && u != Sign::Zero;
    for i in 0..n {
        let j = (i + 1) % n;
        if i.is_multiple_of(64) {
            fieldcraft_model::progress::check()?
        }
        for l in i + 2..n {
            let m = (l + 1) % n;
            if m == i
                || axis.iter().any(|d| {
                    let q = (k + d) % 3;
                    r[i][q].max(r[j][q]) < r[l][q].min(r[m][q]) || r[i][q].min(r[j][q]) > r[l][q].max(r[m][q])
                })
            {
                continue;
            }
            if !same(turn(i, j, l), turn(i, j, m)) && !same(turn(l, m, i), turn(l, m, j)) {
                return Err(invalid("self-intersecting rim"));
            }
        }
    }
    let mut facets = vec![];
    let mut emit = |points: Vec<Vec3>| -> Result<()> {
        let mut face = Polygon::new(points, sub(a, scale(normal, length)))?;
        face.mirror = mirror;
        facets.push(face);
        Ok(())
    };
    if (0..n).all(|i| turn(i, (i + 1) % n, (i + 2) % n) != Sign::Negative) {
        if n == 3 || (n == 4 && (0..4).all(|i| turn(i, (i + 1) % 4, (i + 2) % 4) == Sign::Positive)) {
            emit(r.to_vec())?;
        } else {
            // A central fan keeps circular ends well proportioned and
            // retains collinear subdivisions on rectangular openings.
            let c = add(a, scale(r.iter().map(|&b| sub(b, a)).fold([0.; 3], add), 1. / n as f64));
            for (p, q) in edges(r) {
                emit(vec![p, q, c])?
            }
        }
    } else {
        let mut ids: Vec<_> = (0..n).collect();
        while ids.len() > 2 {
            let count = ids.len();
            let mut found = false;
            for l in 0..count {
                *work = work.checked_sub(count).ok_or_else(budget)?;
                let (i, j, h) = (ids[l], ids[(l + 1) % count], ids[(l + 2) % count]);
                if turn(i, j, h) != Sign::Positive
                    || ids.iter().any(|&v| {
                        v != i
                            && v != j
                            && v != h
                            && turn(i, j, v) != Sign::Negative
                            && turn(j, h, v) != Sign::Negative
                            && turn(h, i, v) != Sign::Negative
                    })
                {
                    continue;
                }
                emit(vec![r[i], r[j], r[h]])?;
                ids.remove((l + 1) % count);
                found = true;
                break;
            }
            if !found {
                return Err(invalid("no valid ear on this rim"));
            }
        }
    }
    Ok(facets)
}

// Select one simple ring or one chain in the plane. For example, on a
// half-cylinder close the two semicircles along their diameters, leaving
// a single rectangle for the symmetry mirror. Never bridge two chains.
fn plane_contour(seams: &Seams, points: &[Vec3]) -> Result<Vec<Vec3>> {
    let &[a, b, c] = points else { return Err(invalid("choose three nodes on the plane")) };
    let n = unit(cross(sub(b, a), sub(c, a))).ok_or_else(|| invalid("collinear plane nodes"))?;
    let scale = norm(sub(b, a)).max(norm(sub(c, a)));
    let on = |key: Key| {
        let v = sub(key.map(f64::from_bits), a);
        dot(n, v).abs() <= f64::EPSILON.sqrt() * scale.max(norm(v))
    };
    let mut included = Seams::new();
    let mut from = BTreeSet::new();
    let mut to = BTreeSet::new();
    for (&(u, v), &free) in seams {
        if free && on(u) && on(v) {
            included.insert((u, v), true);
            from.insert(u);
            to.insert(v);
        }
    }
    let starts = from.difference(&to).copied().collect::<Vec<_>>();
    let ends = to.difference(&from).copied().collect::<Vec<_>>();
    if let ([s], [e]) = (starts.as_slice(), ends.as_slice()) {
        included.insert((*e, *s), true);
    }
    let mut paths = rings(&included)?;
    if paths.len() != 1 {
        return Err(invalid("select a plane containing exactly one rim or free chain"));
    }
    paths.pop().ok_or_else(|| invalid("no edges on plane"))
}

// Automatic contours are simple disks. Do not silently fill a hole
// twice (for example the two rims at the end of an annular gap).
// Separating axes for convex polygons, Ericson, Real-Time Collision
// Detection §5.2.1. Test the convex facets after dominant-axis projection.
fn check_disjoint(a: &[Polygon], b: &[Polygon], work: &mut usize) -> Result<()> {
    let (Some(first), Some(second)) = (a.first(), b.first()) else { return Ok(()) };
    let n = first.n;
    if norm(cross(n, second.n)) > f64::EPSILON.sqrt()
        || dot(n, sub(first.center, second.center)).abs() > f64::EPSILON.sqrt() * first.area.max(second.area).sqrt()
    {
        return Ok(());
    }
    *work = work.checked_sub(a.len().saturating_mul(b.len())).ok_or_else(|| Error::Limit("too much work checking coplanar openings".into()))?;
    let mut k = 0;
    for j in 1..3 {
        if n[j].abs() > n[k].abs() {
            k = j
        }
    }
    let project = |f: &Polygon| {
        f.p.iter().map(|p| Point2::new(p[(k + 1) % 3], p[(k + 2) % 3]).map_err(|_| invalid("coordinates out of range"))).collect::<Result<Vec<_>>>()
    };
    let separates = |p: &[Point2], q: &[Point2]| {
        let interior = orient2d(&p[0], &p[1], &p[2]);
        p.iter().zip(p.iter().cycle().skip(1)).any(|(x, y)| q.iter().all(|v| orient2d(x, y, v) != interior))
    };
    let other = b.iter().map(project).collect::<Result<Vec<_>>>()?;
    for f in a {
        fieldcraft_model::progress::check()?;
        let p = project(f)?;
        if other.iter().any(|q| !separates(&p, q) && !separates(q, &p)) {
            return Err(invalid("overlapping or nested rims. Split the annulus into non-overlapping polygons"));
        }
    }
    Ok(())
}

/// Explicit polygons first (they can split one bent rim into two planar
/// ones), then numbered rims, then one optional rule for the remainder.
pub(super) fn make(model: &Model, base: Vec3, p: &[Polygon], rules: &[Closure]) -> Result<Vec<Cap>> {
    if rules.len() > MAX_GROUPS {
        return Err(Error::Limit("too many closure rules".into()));
    }
    let mut seams = Seams::new();
    for f in p {
        insert(&mut seams, &f.p)?
    }
    let mut caps = vec![];
    let mut work = 1usize << 26;
    let mut assigned = BTreeMap::new();
    for (i, c) in rules.iter().enumerate() {
        if let Some(name) = &c.face_group {
            let set = model.resolve_set(name)?;
            if set.faces.is_empty() || c.rim.is_some() || !c.nodes.is_empty() {
                return Err(invalid("select a group of faces without nodes or rim number"));
            }
            if set.faces.len().saturating_add(caps.len()) > 1 << 18 {
                return Err(Error::Limit("too many virtual faces".into()));
            }
            let mut origin = Some(base);
            for f in set.faces {
                let mut facet = super::groups::polygon(model, f, &mut origin)?;
                facet.mirror = c.kind == BoundaryKind::Specular;
                insert(&mut seams, &facet.p)?;
                caps.push(Cap { rule: i, rim: None, points: facet.p.clone(), facets: vec![facet] });
            }
            continue;
        }
        if c.plane && c.nodes.len() != 3 {
            return Err(invalid("choose three nodes on the plane"));
        }
        if c.nodes.len() > MAX_RING {
            return Err(invalid("too many polygon nodes"));
        }
        if c.nodes.is_empty() {
            if assigned.insert(c.rim, i).is_some() {
                return Err(invalid("duplicate closure rule"));
            }
            continue;
        }
        let mut points = c
            .nodes
            .iter()
            .map(|&label| model.node(label).map(|v| sub(v.xyz, base)).ok_or_else(|| invalid("unknown boundary node")))
            .collect::<Result<Vec<_>>>()?;
        if c.plane {
            work = work.checked_sub(seams.len()).ok_or_else(|| Error::Limit("too much plane selection work".into()))?;
            points = plane_contour(&seams, &points)?;
        }
        let reverse = edges(&points)
            .find_map(|(a, b)| {
                let (a, b) = (key(a), key(b));
                if seams.get(&(a, b)) == Some(&true) {
                    Some(false)
                } else if seams.get(&(b, a)) == Some(&true) {
                    Some(true)
                } else {
                    None
                }
            })
            .ok_or_else(|| invalid("node polygon must share an open edge with the cavity"))?;
        if reverse {
            points.reverse()
        }
        insert(&mut seams, &points)?;
        let facets = triangulate(&points, c.kind == BoundaryKind::Specular, &mut work)?;
        caps.push(Cap { rule: i, rim: None, points, facets })
    }
    let start = caps.len();
    let remaining = rings(&seams)?;
    for (index, points) in remaining.into_iter().enumerate() {
        let rim = Some(index + 1);
        let Some(&i) = assigned.get(&rim).or_else(|| assigned.get(&None)) else { return Err(invalid(&format!("rim {} is still open", index + 1))) };
        let facets = triangulate(&points, rules[i].kind == BoundaryKind::Specular, &mut work)?;
        for other in caps.iter().skip(start) {
            check_disjoint(&other.facets, &facets, &mut work)?;
        }
        caps.push(Cap { rule: i, rim, points, facets });
    }
    if caps.iter().map(|c| c.rule).collect::<BTreeSet<_>>().len() != rules.len() {
        return Err(invalid("a closure rule matches no opening"));
    }
    Ok(caps)
}

pub(super) fn detect(p: &[Polygon]) -> Result<Vec<Vec<Vec3>>> {
    let mut seams = Seams::new();
    for f in p {
        insert(&mut seams, &f.p)?
    }
    rings(&seams)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn concave_opening_preserves_area_and_perimeter_vertices() {
        let r = [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.], [2., 1., 0.], [1., 1., 0.], [1., 2., 0.], [0., 2., 0.]];
        let mut work = 1000;
        let f = triangulate(&r, true, &mut work).unwrap();
        assert_eq!(f.len(), r.len() - 2);
        assert!(f.iter().all(|p| p.mirror && p.n[2] > 0.));
        assert_eq!(f.iter().map(|p| p.area).sum::<f64>(), 3.);
    }
    #[test]
    fn coplanar_disks_must_not_cover_each_other() {
        let disk = |x: f64, z: f64, r: f64| {
            let p = (0..16)
                .map(|i| {
                    let phi = std::f64::consts::TAU * f64::from(i) / 16.;
                    [x + r * libm::cos(phi), r * libm::sin(phi), z]
                })
                .collect::<Vec<_>>();
            triangulate(&p, true, &mut 1000).unwrap()
        };
        let a = disk(0., 0., 1.);
        assert!(check_disjoint(&a, &disk(0., 0., 0.5), &mut 1000).is_err());
        assert!(check_disjoint(&a, &disk(1.5, 0., 1.), &mut 1000).is_err());
        assert!(check_disjoint(&a, &disk(3., 0., 1.), &mut 1000).is_ok());
        assert!(check_disjoint(&a, &disk(0., 1., 1.), &mut 1000).is_ok());
    }
    #[test]
    fn nonplanar_and_crossed_rims_refused() {
        let mut work = 1000;
        assert!(triangulate(&[[0., 0., 0.], [1., 0., 0.], [1., 1., 0.1], [0., 1., 0.]], true, &mut work).is_err());
        assert!(triangulate(&[[0., 0., 0.], [1., 1., 0.], [0., 1., 0.], [2., 0., 0.]], false, &mut work).is_err());
    }
}
