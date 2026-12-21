//! Direct view factors by cosine-weighted ray counting (Cumber, IJHMT 2022,
//! S0017931022001806). Four Sobol coordinates for location and direction
//! (Joe & Kuo, SIAM J Sci Comput 30, 2008, D(6) first four dimensions).
//! Median BVH and slab test as in Pharr, Jakob & Humphreys, PBRT 4e, ch. 6.
//! Visibility uses the nearest intersection, including opaque obstacles.
use crate::{Error, Result};
use fieldcraft_fem::frame::{Vec3, add, cross, dot, norm, scale, sub, unit};
use std::collections::BTreeMap;

#[derive(Clone, Debug)]
pub(super) struct Polygon {
    p: Vec<Vec3>,
    n: Vec3,
    u: Vec3,
    v: Vec3,
    center: Vec3,
    fraction: f64,
    pub area: f64,
}

fn edges(p: &[Vec3]) -> impl Iterator<Item = (Vec3, Vec3)> + '_ {
    p.iter().copied().zip(p.iter().copied().cycle().skip(1))
}

impl Polygon {
    // All points are local to the same origin. Normals point out of the solid.
    pub fn new(mut p: Vec<Vec3>, solid: Vec3) -> Result<Self> {
        let invalid = || Error::Invalid("enclosure needs convex, planar, non-degenerate linear solid faces".into());
        if !matches!(p.len(), 3 | 4) {
            return Err(invalid());
        }
        let a = p[0];
        let first = cross(sub(p[1], a), sub(p[2], a));
        let mut n = unit(first).ok_or_else(invalid)?;
        let d = dot(n, sub(solid, a));
        if !d.is_finite() || d == 0. {
            return Err(invalid());
        }
        if d > 0. {
            n = scale(n, -1.);
            p[1..].reverse();
        }
        let length = edges(&p).map(|(a, b)| norm(sub(a, b))).fold(0., f64::max);
        if !length.is_finite() || p.iter().any(|b| dot(n, sub(*b, a)).abs() > length * f64::EPSILON.sqrt()) {
            return Err(invalid());
        }
        for ((a, b), (_, c)) in edges(&p).zip(edges(&p).chain(edges(&p)).skip(1)) {
            let turn = dot(n, cross(sub(b, a), sub(c, b)));
            if !turn.is_finite() || turn <= 0. {
                return Err(invalid());
            }
        }
        let u = unit(sub(p[1], a)).ok_or_else(invalid)?;
        let v = cross(n, u);
        let center = scale(p.iter().copied().fold([0.; 3], add), 1. / p.len() as f64);
        let tri = norm(cross(sub(p[1], a), sub(p[2], a)));
        let total = tri + p.get(3).map_or(0., |b| norm(cross(sub(p[2], a), sub(*b, a))));
        if !(total.is_finite() && total > 0.) {
            return Err(invalid());
        }
        Ok(Self { p, n, u, v, center, fraction: tri / total, area: total * 0.5 })
    }

    fn ray(&self, s: &Sample) -> Ray {
        let a = self.p[0];
        let (b, c, x) = if s.x < self.fraction {
            (self.p[1], self.p[2], s.x / self.fraction)
        } else {
            (self.p[2], self.p[3], (s.x - self.fraction) / (1. - self.fraction))
        };
        let r = x.sqrt();
        let o = add(a, add(scale(sub(b, a), r * (1. - s.y)), scale(sub(c, a), r * s.y)));
        let d = add(scale(self.n, s.dir[2]), add(scale(self.u, s.dir[0]), scale(self.v, s.dir[1])));
        Ray { o, d, inv: d.map(|x| 1. / x) }
    }

    fn hit(&self, r: &Ray, nearest: f64) -> Option<(f64, bool)> {
        let cos = dot(r.d, self.n);
        let t = dot(sub(self.p[0], r.o), self.n) / cos;
        if !(t > 0. && t < nearest) {
            return None;
        }
        let point = add(r.o, scale(r.d, t));
        edges(&self.p).all(|(a, b)| dot(cross(sub(b, a), sub(point, a)), self.n) >= 0.).then_some((t, cos < 0.))
    }
}

// Coincident coordinates are allowed across independent meshes, never a
// tolerance-based weld that could hide a real opening.
pub(super) fn closed(p: &[Polygon]) -> Result<()> {
    let mut seams = BTreeMap::new();
    let key = |a: Vec3| a.map(|x| if x == 0. { 0 } else { x.to_bits() });
    for (a, b) in p.iter().flat_map(|f| edges(&f.p)) {
        let (a, b) = (key(a), key(b));
        let entry = seams.entry((a.min(b), a.max(b))).or_insert((0usize, 0usize));
        if a < b { entry.0 += 1 } else { entry.1 += 1 }
    }
    if seams.is_empty() || seams.values().any(|counts| *counts != (1, 1)) {
        return Err(Error::Invalid(
            "open, duplicated or inconsistently oriented enclosure. Each boundary edge needs exactly two opposite uses with matching vertices".into(),
        ));
    }
    Ok(())
}

pub(super) struct Sample {
    x: f64,
    y: f64,
    dir: Vec3,
}
pub(super) fn samples(count: usize) -> Vec<Sample> {
    // Digital net in Gray order. Truncate at the supported 16 bits and
    // use cell centres so neither poles nor vertices are sampled.
    let mut directions = [[0u32; 4]; 16];
    for i in 0..16 {
        let high = 1u32 << (15 - i);
        directions[i][0] = high;
        directions[i][1] = if i == 0 { high } else { directions[i - 1][1] ^ (directions[i - 1][1] >> 1) };
        directions[i][2] = if i < 2 { [1, 3][i] * high } else { directions[i - 2][2] ^ (directions[i - 2][2] >> 2) ^ directions[i - 1][2] };
        directions[i][3] = if i < 3 { [1, 3, 1][i] * high } else { directions[i - 3][3] ^ (directions[i - 3][3] >> 3) ^ directions[i - 2][3] };
    }
    let mut state = [0u32; 4];
    (0..count)
        .map(|i| {
            if let Some(bits) = directions.get(i.trailing_zeros() as usize) {
                for (s, b) in state.iter_mut().zip(bits) {
                    *s ^= *b
                }
            }
            let [x, y, w, z] = state.map(|s| (s as f64 + 0.5) / 65536.);
            let phi = std::f64::consts::TAU * z;
            Sample { x, y, dir: [w.sqrt() * libm::cos(phi), w.sqrt() * libm::sin(phi), (1. - w).sqrt()] }
        })
        .collect()
}

struct Ray {
    o: Vec3,
    d: Vec3,
    inv: Vec3,
}
struct Hit {
    distance: f64,
    id: Option<usize>,
}
pub(super) struct Tree {
    lo: Vec3,
    hi: Vec3,
    branch: Branch,
}
enum Branch {
    Leaf(Vec<usize>),
    Split(usize, Box<Tree>, Box<Tree>),
}
impl Tree {
    pub fn new(p: &[Polygon], ids: &mut [usize]) -> Self {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for a in ids.iter().flat_map(|&id| &p[id].p) {
            for k in 0..3 {
                lo[k] = lo[k].min(a[k]);
                hi[k] = hi[k].max(a[k])
            }
        }
        let branch = if ids.len() <= 4 {
            Branch::Leaf(ids.to_vec())
        } else {
            let extent = sub(hi, lo);
            let mut k = 0;
            for j in 1..3 {
                if extent[j] > extent[k] {
                    k = j
                }
            }
            let m = ids.len() / 2;
            ids.select_nth_unstable_by(m, |&a, &b| p[a].center[k].total_cmp(&p[b].center[k]).then(a.cmp(&b)));
            let (left, right) = ids.split_at_mut(m);
            Branch::Split(k, Box::new(Self::new(p, left)), Box::new(Self::new(p, right)))
        };
        Self { lo, hi, branch }
    }

    fn trace(&self, p: &[Polygon], src: usize, r: &Ray, hit: &mut Hit) {
        let (mut near, mut far) = (0_f64, hit.distance);
        for k in 0..3 {
            if r.d[k] == 0. {
                if r.o[k] < self.lo[k] || r.o[k] > self.hi[k] {
                    return;
                }
            } else {
                let a = (self.lo[k] - r.o[k]) * r.inv[k];
                let b = (self.hi[k] - r.o[k]) * r.inv[k];
                near = near.max(a.min(b));
                far = far.min(a.max(b));
                if far < near {
                    return;
                }
            }
        }
        match &self.branch {
            Branch::Leaf(ids) => {
                for &id in ids {
                    if id != src
                        && let Some((distance, front)) = p[id].hit(r, hit.distance)
                    {
                        *hit = Hit { distance, id: front.then_some(id) };
                    }
                }
            }
            Branch::Split(k, l, h) => {
                let (a, b) = if r.d[*k] > 0. { (l, h) } else { (h, l) };
                a.trace(p, src, r, hit);
                b.trace(p, src, r, hit);
            }
        }
    }

    pub fn row(&self, p: &[Polygon], src: usize, samples: &[Sample]) -> Result<Vec<(usize, usize)>> {
        let mut hits = Vec::with_capacity(samples.len());
        for s in samples {
            let mut hit = Hit { distance: f64::INFINITY, id: None };
            self.trace(p, src, &p[src].ray(s), &mut hit);
            hits.push(hit.id.ok_or_else(|| {
                Error::Invalid(format!("ray from patch {} escaped or struck a back face. Check enclosure orientation and closure", src + 1))
            })?);
        }
        hits.sort_unstable();
        Ok(hits.chunk_by(|a, b| a == b).map(|v| (v[0], v.len())).collect())
    }
}
