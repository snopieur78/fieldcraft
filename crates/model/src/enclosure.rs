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
    pub surfaces: Vec<EnclosureSurface>,
    #[serde(default = "default_rays")]
    pub rays_per_face: usize,
}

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
    fn references_survive_round_trip_and_bad_edits_are_atomic() {
        let mut m = Model::default();
        m.add_set("Wall", Set { nodes: vec![1], ..Default::default() }).unwrap();
        let c = RadiativeEnclosure { surfaces: vec![EnclosureSurface { set: "Wall".into(), emissivity: 0.6 }], rays_per_face: default_rays() };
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
