//! A massless interface between two face sets, active in heat solves. The two
//! temperatures remain independent. Fourier's law for a layer with negligible
//! heat capacity gives q = h (T_a - T_b), h = k / thickness (Carslaw & Jaeger,
//! Conduction of Heat in Solids, 2nd ed., 1959, ch. I).
use crate::{Error, Model, Result, context, insert_new, remove_existing, replace_existing, require};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ThermalCoupling {
    pub surface_a: String,
    pub surface_b: String,
    /// Conductance per unit area in W/(m² K).
    pub conductance: f64,
    /// Maximum separation along the normal in m. Zero for coincident faces.
    pub max_gap: f64,
}

impl Model {
    pub fn thermal_couplings(&self) -> &BTreeMap<String, ThermalCoupling> {
        &self.thermal_couplings
    }

    pub fn thermal_coupling(&self, name: &str) -> Option<&ThermalCoupling> {
        self.thermal_couplings.get(name)
    }

    fn check_thermal_coupling(&self, name: &str, c: &ThermalCoupling) -> Result<()> {
        let at = |e| context("thermal coupling", name, e);
        if !(c.conductance.is_finite() && c.conductance > 0.0) {
            return Err(at(Error::Invalid("conductance per area must be finite and positive".into())));
        }
        if !(c.max_gap.is_finite() && c.max_gap >= 0.0) {
            return Err(at(Error::Invalid("maximum gap must be finite and non-negative".into())));
        }
        if c.surface_a == c.surface_b {
            return Err(at(Error::Invalid("choose two different surfaces".into())));
        }
        for set in [&c.surface_a, &c.surface_b] {
            require(&self.sets, "set", set).map_err(at)?;
        }
        Ok(())
    }

    pub fn add_thermal_coupling(&mut self, name: &str, c: ThermalCoupling) -> Result<()> {
        self.check_thermal_coupling(name, &c)?;
        // The same interaction count limit as perfect thermal interfaces.
        if self.thermal_couplings.len() >= crate::tie::MAX_TIES {
            return Err(Error::Limit(format!("a model holds at most {} thermal couplings", crate::tie::MAX_TIES)));
        }
        insert_new(&mut self.thermal_couplings, "thermal coupling", name, c)
    }

    pub fn replace_thermal_coupling(&mut self, name: &str, c: ThermalCoupling) -> Result<()> {
        self.check_thermal_coupling(name, &c)?;
        replace_existing(&mut self.thermal_couplings, "thermal coupling", name, c)
    }

    pub fn remove_thermal_coupling(&mut self, name: &str) -> Result<()> {
        remove_existing(&mut self.thermal_couplings, "thermal coupling", name).map(|_| ())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Set, rename::Kind};

    #[test]
    fn interfaces_follow_sets_and_validate_changes_and_files() {
        let mut m = Model::default();
        for n in ["A", "B"] {
            m.add_set(n, Set { nodes: vec![1], ..Default::default() }).unwrap();
        }
        let c = ThermalCoupling { surface_a: "A".into(), surface_b: "B".into(), conductance: 4.0, max_gap: 0.0 };
        m.add_thermal_coupling("gap", c.clone()).unwrap();
        for bad in [
            ThermalCoupling { surface_a: "B".into(), ..c.clone() },
            ThermalCoupling { surface_b: "none".into(), ..c.clone() },
            ThermalCoupling { conductance: f64::NAN, ..c.clone() },
            ThermalCoupling { conductance: 0.0, ..c.clone() },
            ThermalCoupling { max_gap: -1.0, ..c.clone() },
        ] {
            assert!(m.replace_thermal_coupling("gap", bad).is_err());
        }
        assert_eq!(m.thermal_coupling("gap"), Some(&c));
        m.rename(Kind::Set, "B", "cold").unwrap();
        assert_eq!(m.thermal_coupling("gap").unwrap().surface_b, "cold");
        assert!(m.remove_set("cold").is_err());
        let mut v = serde_json::to_value(&m).unwrap();
        assert_eq!(serde_json::from_value::<Model>(v.clone()).unwrap(), m);
        v["thermal_couplings"]["gap"]["conductance"] = serde_json::json!(-1);
        assert!(serde_json::from_value::<Model>(v).is_err());
        m.remove_thermal_coupling("gap").unwrap();
        m.remove_set("cold").unwrap();
    }
}
