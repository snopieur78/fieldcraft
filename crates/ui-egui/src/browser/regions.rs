//! Browser links and top-level definitions address the same mesh regions.
//! Use the model's set references, independently of symbol visibility or sampling.
use super::{Def, Model};

impl Def {
    pub(crate) fn mesh_sets(self, m: &Model, name: &str) -> Vec<String> {
        let single = |set: Option<&str>| set.into_iter().map(str::to_owned).collect();
        match self {
            Self::Set => vec![name.to_owned()],
            Self::Load => single(m.load(name).and_then(|l| l.set())),
            Self::BoundaryCondition => single(m.boundary_condition(name).and_then(|b| b.target().set())),
            Self::Section => single(m.section(name).map(|s| s.set.as_str())),
            Self::Material => m.sections().values().filter(|s| s.material == name).map(|s| s.set.clone()).collect(),
            Self::Coupling => single(m.coupling(name).map(|c| c.set.as_str())),
            Self::ReferencePoint => m.couplings().values().filter(|c| c.reference_point == name).map(|c| c.set.clone()).collect(),
            Self::Contact => m.contact(name).into_iter().flat_map(|c| c.surfaces.sets()).map(str::to_owned).collect(),
            Self::Tie => m.tie(name).map(|c| vec![c.main.clone(), c.secondary.clone()]).unwrap_or_default(),
            Self::Bond => m.bond(name).map(|c| vec![c.first.clone(), c.second.clone()]).unwrap_or_default(),
            Self::Mass => single(m.mass(name).and_then(|p| p.target.set())),
            Self::Spring => m.spring(name).into_iter().flat_map(|s| s.targets()).filter_map(|t| t.set().map(str::to_owned)).collect(),
            Self::Connector => m.connector(name).into_iter().flat_map(|c| c.targets()).filter_map(|t| t.set().map(str::to_owned)).collect(),
            Self::RadiativeEnclosure => {
                m.radiative_enclosures().get(name).map(|c| c.surfaces.iter().map(|s| s.set.clone()).collect()).unwrap_or_default()
            }
            Self::ThermalCoupling | Self::RadiativeThermalCoupling => {
                m.thermal_coupling(name).map(|c| vec![c.surface_a.clone(), c.surface_b.clone()]).unwrap_or_default()
            }
            _ => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ModelApp;
    use fieldcraft_engine::Session;
    use serde_json::{Value, json};

    fn model(recipe: &str) -> ModelApp {
        let mut app = ModelApp::new(Session::default());
        let mut script: Value = serde_json::from_str(recipe).unwrap();
        script.as_array_mut().unwrap().retain(|step| step["command"] != "solve.heat");
        app.run_script(&script).unwrap();
        app
    }

    #[test]
    fn both_plate_loads_light_the_top_faces_without_picking_them() {
        let mut app = model(include_str!("../../../../examples/thermal-solar/recipe.json"));
        let revision = app.session.revision();
        for name in ["Air", "Soleil"] {
            app.select_definition(Some((Def::Load, name.into())));
            assert_eq!(app.selected_sets(), ["Dessus"]);
            let (key, layer) = app.overlay();
            assert_eq!(layer.tris.len(), 2 * 4 * 4);
            assert!(layer.tris.iter().flat_map(|t| t.p).all(|p| (p.z - 0.1).abs() < 1e-12));
            assert!(!layer.lines.is_empty());
            assert!(app.pick.selection.is_empty());
            assert_eq!(app.overlay().0, key);
        }
        for (def, name) in [(Def::Section, "Volume"), (Def::Material, "Solide")] {
            app.select_definition(Some((def, name.into())));
            assert_eq!(app.overlay().1.tris.len(), 6 * 2 * 4 * 4);
        }
        app.select_definition(None);
        assert!(app.overlay().1.tris.is_empty());
        assert_eq!(app.session.revision(), revision);
    }

    #[test]
    fn a_mixed_group_shows_only_the_members_used_by_the_load() {
        let mut app = model(include_str!("../../../../examples/thermal-bars/recipe.json"));
        app.run("model.set.create", json!({"name":"Mixed","elements":[1],"faces":[{"element":10,"face":4}]})).unwrap();
        app.run("model.load.create", json!({"type":"surface_flux","name":"Skin","set":"Mixed","flux":15})).unwrap();
        app.run("model.load.create", json!({"type":"heat_source","name":"Body","set":"Mixed","power":15})).unwrap();
        app.select_definition(Some((Def::Load, "Skin".into())));
        let skin = app.overlay().1;
        assert_eq!(skin.tris.len(), 2);
        assert!(skin.tris.iter().flat_map(|t| t.p).all(|p| (p.x - 0.1).abs() < 1e-12));
        app.select_definition(Some((Def::Load, "Body".into())));
        let body = app.overlay().1;
        assert!(!body.tris.is_empty());
        assert!(body.tris.iter().flat_map(|t| t.p).all(|p| p.x < 0.02));
    }

    #[test]
    fn changing_the_definition_or_draft_replaces_the_previous_region() {
        let mut app = model(include_str!("../../../../examples/thermal-bars/recipe.json"));
        app.run("model.load.create", json!({"name":"Film","type":"convection","film":10,"sink":30,"set":"Interface-A"})).unwrap();
        for (kind, name, count) in [
            (Def::BoundaryCondition, "Chaud", 8),
            (Def::BoundaryCondition, "Froid", 32),
            (Def::Load, "Film", 8),
            (Def::ThermalCoupling, "Jonction", 40),
        ] {
            app.select_definition(Some((kind, name.into())));
            assert_eq!(app.overlay().1.tris.len(), count, "{name}");
        }
        app.open_form("model.load.edit", json!({"name":"Film","type":"convection","film":10,"sink":30,"set":"Interface-B"}));
        assert_eq!(app.overlay().1.tris.len(), 32);
        app.close_dialog();
        app.select_definition(Some((Def::Load, "Film".into())));
        assert_eq!(app.overlay().1.tris.len(), 8);
        app.run("solve.heat", json!({"step":"Thermique"})).unwrap();
        app.run("results.contour", json!({"step":"Thermique","field":"temperature"})).unwrap();
        app.select_definition(Some((Def::BoundaryCondition, "Chaud".into())));
        assert!(app.plot().is_some());
        let (_, layer) = app.overlay();
        assert!(layer.tris.is_empty());
        assert!(!layer.lines.is_empty());
    }
}
