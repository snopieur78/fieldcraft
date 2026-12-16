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
    /// Resolve the physical thickness from the mesh at every solve.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub from_geometry: bool,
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
    /// Kept for existing files and result signatures. No longer limits separation.
    #[serde(default)]
    pub max_gap: f64,
}

impl ThermalCoupling {
    /// Effective emissivity of parallel diffuse gray surfaces (unit view factor).
    /// This form of 1/(1/a + 1/b - 1) avoids reciprocals of tiny emissivities.
    pub fn effective_emissivity(a: f64, b: f64) -> Option<f64> {
        if !(a > 0. && a <= 1. && b > 0. && b <= 1.) {
            return None;
        }
        let (lo, hi) = (a.min(b), a.max(b));
        Some(lo / (1. + lo / hi - lo))
    }

    /// Valid definitions have exactly one mechanism. Both emissivities are required together.
    pub fn is_radiative(&self) -> bool {
        self.emissivity_a.is_some()
    }
}

impl Model {
    /// Split the combined definitions saved by the nonlinear gap prototype.
    /// Reserve every original name before assigning names to the extra objects.
    pub(crate) fn load_thermal_couplings(&mut self, saved: BTreeMap<String, ThermalCoupling>) -> Result<()> {
        let mut radiation = Vec::new();
        for (name, mut c) in saved {
            if c.is_radiative() && (c.conductance.is_some() || c.thickness.is_some()) {
                let r = ThermalCoupling {
                    surface_a: c.surface_a.clone(),
                    surface_b: c.surface_b.clone(),
                    max_gap: c.max_gap,
                    emissivity_a: c.emissivity_a.take(),
                    emissivity_b: c.emissivity_b.take(),
                    ..Default::default()
                };
                radiation.push((name.clone(), r));
            }
            self.add_thermal_coupling(&name, c)?;
        }
        for (name, r) in radiation {
            let key = (0..=crate::tie::MAX_TIES)
                .find_map(|i| {
                    let suffix = if i == 0 { "_Radiation".into() } else { format!("_Radiation{i}") };
                    let mut key = name.clone();
                    key.truncate(crate::MAX_NAME_LEN.saturating_sub(suffix.len()));
                    key.push_str(&suffix);
                    (!self.thermal_couplings.contains_key(&key)).then_some(key)
                })
                .ok_or_else(|| Error::Limit("no available radiative coupling name".into()))?;
            self.add_thermal_coupling(&key, r)?;
        }
        Ok(())
    }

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
        if c.from_geometry && c.thickness.is_some() {
            return Err(invalid("choose geometric or user-defined thickness"));
        }
        let layer = c.from_geometry || c.thickness.is_some();
        if layer != (c.conductivity.is_some() || c.conductivity_table.is_some()) {
            return Err(invalid("a layer needs both thickness and conductivity"));
        }
        if c.conductance.is_some() && layer {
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
        if c.conductance.is_none() && !layer && c.emissivity_a.is_none() {
            return Err(invalid("specify conductance, a conducting layer or two emissivities"));
        }
        if c.is_radiative() && (c.conductance.is_some() || layer) {
            return Err(invalid("use separate conductive and radiative thermal couplings on the same pair of surfaces"));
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
        if self.thermal_coupling(name).is_some_and(|old| old.is_radiative() != c.is_radiative()) {
            return Err(Error::Invalid(format!("thermal coupling `{name}`: cannot change the heat transfer mechanism")));
        }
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
    fn combined_prototype_definitions_split_without_overwriting_names() {
        let mut m = Model::default();
        for name in ["A", "B"] {
            m.add_set(name, Set { nodes: vec![1], ..Default::default() }).unwrap();
        }
        let c = ThermalCoupling { surface_a: "A".into(), surface_b: "B".into(), conductance: Some(4.), ..Default::default() };
        let old = ThermalCoupling { emissivity_a: Some(0.8), emissivity_b: Some(0.6), ..c.clone() };
        assert!(m.add_thermal_coupling("Gas", old.clone()).is_err());
        m.load_thermal_couplings(BTreeMap::from([("Gas".into(), old), ("Gas_Radiation".into(), c.clone())])).unwrap();
        assert_eq!(m.thermal_coupling("Gas"), Some(&c));
        assert_eq!(m.thermal_coupling("Gas_Radiation"), Some(&c));
        let rad = m.thermal_coupling("Gas_Radiation1").unwrap().clone();
        assert!(rad.is_radiative() && rad.conductance.is_none());
        assert!(m.replace_thermal_coupling("Gas", rad).is_err());
    }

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
            ThermalCoupling { from_geometry: true, conductivity: Some(0.026), ..c.clone() },
            ThermalCoupling { conductance: None, from_geometry: true, thickness: Some(0.01), conductivity: Some(0.026), ..c.clone() },
            ThermalCoupling { conductance: None, from_geometry: true, ..c.clone() },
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
