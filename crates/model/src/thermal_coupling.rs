//! A massless interface between two face sets, active in heat solves. The two
//! temperatures remain independent. Fourier's law for a layer with negligible
//! heat capacity gives q = h (T_a - T_b), h = k / thickness (Carslaw & Jaeger,
//! Conduction of Heat in Solids, 2nd ed., 1959, ch. I). Two large parallel
//! diffuse-gray plates may also exchange radiation (Bergman et al.,
//! Fundamentals of Heat and Mass Transfer, 7th ed., §13.3).
use crate::{Error, Model, Result, TemperatureTable, context, insert_new, remove_existing, replace_existing, require};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ThermalCoupling {
    pub surface_a: String,
    pub surface_b: String,
    /// Direct conductance per unit area in W/(m² K), or a layer below.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub conductance: Option<f64>,
    /// Physical layer thickness in m, independent of the search distance.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub thickness: Option<f64>,
    /// Layer conductivity in W/(m K), or a table at local mean temperature.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub conductivity: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub conductivity_table: Option<String>,
    /// Both emissivities are required for surface-to-surface radiation.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub emissivity_a: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub emissivity_b: Option<f64>,
    /// Maximum separation along the normal in m. Zero for coincident faces.
    pub max_gap: f64,
}

impl Model {
    /// Named gap conductivities shared by any number of interfaces.
    pub fn conductivity_tables(&self) -> &BTreeMap<String, TemperatureTable> {
        &self.conductivity_tables
    }

    pub fn add_conductivity_table(&mut self, name: &str, table: TemperatureTable) -> Result<()> {
        table.validate("gap conductivity")?;
        if self.conductivity_tables.len() >= crate::tie::MAX_TIES {
            return Err(Error::Limit(format!("a model holds at most {} conductivity tables", crate::tie::MAX_TIES)));
        }
        insert_new(&mut self.conductivity_tables, "conductivity table", name, table)
    }

    pub fn replace_conductivity_table(&mut self, name: &str, table: TemperatureTable) -> Result<()> {
        table.validate("gap conductivity")?;
        replace_existing(&mut self.conductivity_tables, "conductivity table", name, table)
    }

    pub fn conductivity_table_users(&self, name: &str) -> Vec<String> {
        self.thermal_couplings
            .iter()
            .filter(|(_, c)| c.conductivity_table.as_deref() == Some(name))
            .map(|(n, _)| format!("thermal coupling `{n}`"))
            .collect()
    }

    pub fn remove_conductivity_table(&mut self, name: &str) -> Result<()> {
        crate::not_in_use("conductivity table", name, self.conductivity_table_users(name))?;
        remove_existing(&mut self.conductivity_tables, "conductivity table", name).map(|_| ())
    }

    pub fn thermal_couplings(&self) -> &BTreeMap<String, ThermalCoupling> {
        &self.thermal_couplings
    }

    pub fn thermal_coupling(&self, name: &str) -> Option<&ThermalCoupling> {
        self.thermal_couplings.get(name)
    }

    fn check_thermal_coupling(&self, name: &str, c: &ThermalCoupling) -> Result<()> {
        let at = |e| context("thermal coupling", name, e);
        let invalid = |msg: &str| at(Error::Invalid(msg.into()));
        for (what, value) in [("conductance per area", c.conductance), ("thickness", c.thickness), ("conductivity", c.conductivity)] {
            if value.is_some_and(|v| !v.is_finite() || v <= 0.0) {
                return Err(invalid(&format!("{what} must be finite and positive")));
            }
        }
        if c.conductivity.is_some() && c.conductivity_table.is_some() {
            return Err(invalid("choose a constant conductivity or a conductivity table"));
        }
        if c.thickness.is_some() != (c.conductivity.is_some() || c.conductivity_table.is_some()) {
            return Err(invalid("a layer needs both thickness and conductivity"));
        }
        if c.conductance.is_some() && c.thickness.is_some() {
            return Err(invalid("choose direct conductance or a layer"));
        }
        if let Some(table) = &c.conductivity_table {
            require(&self.conductivity_tables, "conductivity table", table).map_err(at)?;
        }
        if c.emissivity_a.is_some() != c.emissivity_b.is_some()
            || [c.emissivity_a, c.emissivity_b].into_iter().flatten().any(|e| !(e > 0.0 && e <= 1.0))
        {
            return Err(invalid("radiation needs both surface emissivities in (0, 1]"));
        }
        if c.conductance.is_none() && c.thickness.is_none() && c.emissivity_a.is_none() {
            return Err(invalid("specify conductance, a conducting layer or two emissivities"));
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
    fn shared_tables_follow_renames_and_reject_invalid_edits_or_dangling_references() {
        let mut m = Model::default();
        for n in ["A", "B", "C", "D"] {
            m.add_set(n, Set { nodes: vec![1], ..Default::default() }).unwrap();
        }
        let table = TemperatureTable(vec![[250., 0.02], [350., 0.03]]);
        m.add_conductivity_table("Air", table.clone()).unwrap();
        for (name, a, b) in [("First", "A", "B"), ("Second", "C", "D")] {
            let c = ThermalCoupling {
                surface_a: a.into(),
                surface_b: b.into(),
                thickness: Some(0.01),
                conductivity_table: Some("Air".into()),
                ..Default::default()
            };
            m.add_thermal_coupling(name, c).unwrap();
        }
        m.rename(Kind::ConductivityTable, "Air", "Gas").unwrap();
        assert!(m.thermal_couplings().values().all(|c| c.conductivity_table.as_deref() == Some("Gas")));
        assert!(m.remove_conductivity_table("Gas").is_err());
        for points in [vec![[250., 1.]], vec![[300., 1.], [300., 2.]], vec![[0., 1.], [100., 0.]]] {
            assert!(m.replace_conductivity_table("Gas", TemperatureTable(points)).is_err());
        }
        assert_eq!(m.conductivity_tables().get("Gas"), Some(&table));
        let mut v = serde_json::to_value(&m).unwrap();
        assert_eq!(serde_json::from_value::<Model>(v.clone()).unwrap(), m);
        v["conductivity_tables"] = serde_json::json!({});
        assert!(serde_json::from_value::<Model>(v).is_err());
    }

    #[test]
    fn interfaces_follow_sets_and_validate_changes_and_files() {
        let mut m = Model::default();
        for n in ["A", "B"] {
            m.add_set(n, Set { nodes: vec![1], ..Default::default() }).unwrap();
        }
        let c = ThermalCoupling { surface_a: "A".into(), surface_b: "B".into(), conductance: Some(4.0), ..Default::default() };
        m.add_thermal_coupling("gap", c.clone()).unwrap();
        for bad in [
            ThermalCoupling { surface_a: "B".into(), ..c.clone() },
            ThermalCoupling { surface_b: "none".into(), ..c.clone() },
            ThermalCoupling { conductance: Some(f64::NAN), ..c.clone() },
            ThermalCoupling { conductance: Some(0.0), ..c.clone() },
            ThermalCoupling { conductance: None, ..c.clone() },
            ThermalCoupling { thickness: Some(0.01), ..c.clone() },
            ThermalCoupling { thickness: Some(0.01), conductivity: Some(1.), ..c.clone() },
            ThermalCoupling { emissivity_a: Some(0.8), ..c.clone() },
            ThermalCoupling { emissivity_a: Some(0.), emissivity_b: Some(1.), ..c.clone() },
            ThermalCoupling { emissivity_a: Some(1.), emissivity_b: Some(1.1), ..c.clone() },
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
