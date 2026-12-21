//! Fixed, closed diffuse-gray enclosures (Lienhard & Lienhard, A Heat Transfer
//! Textbook, 3rd ed., §10.4). Only inputs persist. Geometry is resolved at solve time.
use crate::{Error, Model, Result, insert_new, remove_existing, replace_existing, require};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EnclosureSurface {
    pub set: String,
    pub emissivity: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RadiativeEnclosure {
    /// Empty keeps the original strict closed-cavity check.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub closures: Vec<Closure>,
    pub surfaces: Vec<EnclosureSurface>,
    #[serde(default = "default_rays")]
    pub rays_per_face: usize,
}

/// Optical boundaries, without a thermal section or extra degrees of freedom.
/// A mirror is lossless. An opening sees uniform black surroundings.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundaryKind {
    Specular,
    Opening,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AmbientPoint {
    pub time: f64,
    pub temperature: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Closure {
    pub kind: BoundaryKind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub face_group: Option<String>,
    /// One-based planar boundary loop. Omit for all remaining loops.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rim: Option<usize>,
    /// An explicitly ordered polygon takes precedence over auto detection.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub nodes: Vec<u32>,
    /// Use the three nodes to select an entire planar contour.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub plane: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub history: Vec<AmbientPoint>,
}

impl Closure {
    /// Interpolate absolute temperature, holding both endpoint values.
    pub fn ambient(&self, time: f64) -> Option<f64> {
        if self.history.is_empty() {
            return self.temperature;
        }
        let k = self.history.partition_point(|p| p.time <= time);
        let a = self.history.get(k.saturating_sub(1))?;
        let Some(b) = self.history.get(k) else { return Some(a.temperature) };
        if k == 0 {
            return Some(a.temperature);
        }
        Some(a.temperature + (b.temperature - a.temperature) * ((time - a.time) / (b.time - a.time)))
    }
}
pub const MAX_RING: usize = 4096;

// Sampling budget, not an accuracy guarantee. Complete base-two nets only.
pub const fn default_rays() -> usize {
    4096
}
pub const MAX_RAYS: usize = 1 << 16;
pub const MAX_GROUPS: usize = 1024;

impl Model {
    pub fn radiative_enclosures(&self) -> &BTreeMap<String, RadiativeEnclosure> {
        &self.radiative_enclosures
    }

    fn validate_enclosure(&self, name: &str, c: &RadiativeEnclosure) -> Result<()> {
        let invalid = |msg: &str| Error::Invalid(format!("radiative enclosure `{name}`: {msg}"));
        if c.surfaces.is_empty() || c.surfaces.len() > MAX_GROUPS {
            return Err(invalid(&format!("select 1 to {MAX_GROUPS} face groups")));
        }
        if !(256..=MAX_RAYS).contains(&c.rays_per_face) || !c.rays_per_face.is_power_of_two() {
            return Err(invalid(&format!("rays per face must be a power of two from 256 to {MAX_RAYS}")));
        }
        if c.closures.len().saturating_add(c.surfaces.len()) > MAX_GROUPS {
            return Err(invalid("too many wall and closure groups"));
        }
        let mut rims = BTreeSet::new();
        for cap in &c.closures {
            if cap.plane && cap.nodes.len() != 3 {
                return Err(invalid("a closure plane needs three nodes"));
            }
            if let Some(set) = &cap.face_group {
                require(&self.sets, "set", set)?;
                if !cap.nodes.is_empty() || cap.rim.is_some() || c.surfaces.iter().any(|s| &s.set == set) {
                    return Err(invalid("a virtual face group cannot also select nodes, a rim or a physical wall"));
                }
            } else if cap.nodes.is_empty() {
                if cap.rim.is_some_and(|i| !(1..=MAX_GROUPS).contains(&i)) || !rims.insert(cap.rim) {
                    return Err(invalid("use a unique positive rim number or a single default closure"));
                }
            } else if cap.rim.is_some()
                || !(3..=MAX_RING).contains(&cap.nodes.len())
                || cap.nodes.contains(&0)
                || cap.nodes.iter().collect::<BTreeSet<_>>().len() != cap.nodes.len()
            {
                return Err(invalid("give a rim number or an ordered polygon with 3 to 4096 distinct nodes"));
            }
            let valid = |t: f64| t.is_finite() && t >= 0.;
            match cap.kind {
                BoundaryKind::Specular if cap.temperature.is_some() || !cap.history.is_empty() => {
                    return Err(invalid("a specular mirror has no temperature"));
                }
                BoundaryKind::Opening if cap.history.is_empty() && !cap.temperature.is_some_and(valid) => {
                    return Err(invalid("an opening requires a non-negative absolute temperature or temperature history"));
                }
                BoundaryKind::Opening
                    if !cap.history.is_empty()
                        && (cap.temperature.is_some()
                            || !(2..=MAX_RING).contains(&cap.history.len())
                            || cap.history.iter().any(|p| !valid(p.time) || !valid(p.temperature))
                            || cap.history.windows(2).any(|p| p[0].time >= p[1].time)) =>
                {
                    return Err(invalid("use either constant temperature or an increasing time history with 2 to 4096 valid points"));
                }
                _ => {}
            }
        }
        let mut seen = BTreeSet::new();
        for s in &c.surfaces {
            require(&self.sets, "set", &s.set)?;
            if !(s.emissivity > 0. && s.emissivity <= 1.) {
                return Err(invalid("emissivity must be in (0, 1]"));
            }
            if !seen.insert(&s.set) {
                return Err(invalid(&format!("group `{}` appears twice", s.set)));
            }
        }
        Ok(())
    }

    pub fn add_radiative_enclosure(&mut self, name: &str, c: RadiativeEnclosure) -> Result<()> {
        self.validate_enclosure(name, &c)?;
        if self.radiative_enclosures.len() >= crate::tie::MAX_TIES {
            return Err(Error::Limit("too many radiative enclosures".into()));
        }
        insert_new(&mut self.radiative_enclosures, "radiative enclosure", name, c)
    }

    pub fn replace_radiative_enclosure(&mut self, name: &str, c: RadiativeEnclosure) -> Result<()> {
        self.validate_enclosure(name, &c)?;
        replace_existing(&mut self.radiative_enclosures, "radiative enclosure", name, c)
    }

    pub fn remove_radiative_enclosure(&mut self, name: &str) -> Result<()> {
        remove_existing(&mut self.radiative_enclosures, "radiative enclosure", name).map(|_| ())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Set, rename::Kind};

    #[test]
    fn optical_boundaries_validate_and_interpolate() {
        let mut c = Closure {
            kind: BoundaryKind::Opening,
            rim: None,
            face_group: None,
            plane: false,
            nodes: vec![],
            temperature: None,
            history: vec![AmbientPoint { time: 0., temperature: 300. }, AmbientPoint { time: 2., temperature: 400. }],
        };
        assert_eq!(c.ambient(1.), Some(350.));
        assert_eq!(c.ambient(4.), Some(400.));
        let mut m = Model::default();
        m.add_set("a", Set { nodes: vec![1], ..Default::default() }).unwrap();
        let def = |cap| RadiativeEnclosure {
            surfaces: vec![EnclosureSurface { set: "a".into(), emissivity: 1. }],
            closures: vec![cap],
            rays_per_face: 256,
        };
        m.add_radiative_enclosure("box", def(c.clone())).unwrap();
        let copy: Model = serde_json::from_value(serde_json::to_value(&m).unwrap()).unwrap();
        assert_eq!(copy.radiative_enclosures(), m.radiative_enclosures());
        c.history[1].time = 0.;
        assert!(m.replace_radiative_enclosure("box", def(c.clone())).is_err());
        c.kind = BoundaryKind::Specular;
        assert!(m.replace_radiative_enclosure("box", def(c)).is_err());
    }

    #[test]
    fn references_survive_round_trip_and_bad_edits_are_atomic() {
        let mut m = Model::default();
        m.add_set("Wall", Set { nodes: vec![1], ..Default::default() }).unwrap();
        let c = RadiativeEnclosure {
            closures: vec![],
            surfaces: vec![EnclosureSurface { set: "Wall".into(), emissivity: 0.6 }],
            rays_per_face: default_rays(),
        };
        m.add_radiative_enclosure("Box", c.clone()).unwrap();
        for eps in [0., -0.1, f64::NAN, 1.1] {
            let mut bad = c.clone();
            bad.surfaces[0].emissivity = eps;
            assert!(m.replace_radiative_enclosure("Box", bad).is_err());
        }
        for rays in [0, 1, 257, usize::MAX] {
            assert!(m.replace_radiative_enclosure("Box", RadiativeEnclosure { rays_per_face: rays, ..c.clone() }).is_err());
        }
        let mut duplicate = c.clone();
        duplicate.surfaces.extend(c.surfaces.clone());
        assert!(m.add_radiative_enclosure("Other", duplicate).is_err());
        assert_eq!(m.radiative_enclosures()["Box"], c);
        assert!(m.remove_set("Wall").is_err());
        m.rename(Kind::Set, "Wall", "Inside").unwrap();
        let mut saved = serde_json::to_value(&m).unwrap();
        let mut re: Model = serde_json::from_value(saved.clone()).unwrap();
        assert_eq!(re.radiative_enclosures()["Box"].surfaces[0].set, "Inside");
        saved["radiative_enclosures"]["Box"]["surfaces"][0]["set"] = "Missing".into();
        assert!(serde_json::from_value::<Model>(saved).is_err());
        re.remove_radiative_enclosure("Box").unwrap();
        re.remove_set("Inside").unwrap();
    }
}
