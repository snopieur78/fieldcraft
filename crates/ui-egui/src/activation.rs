//! Step choices for a new load or boundary condition, before its other fields are complete.
//! Only the chosen step name goes into the command, so replay never infers a new assignment.
use fieldcraft_model::{Model, Procedure};
use serde_json::{Map, Value};

const BC: &str = "model.boundary_condition.create";
const LOAD: &str = "model.load.create";

pub fn choices(model: &Model, command: &str, fields: &Map<String, Value>) -> Option<Vec<String>> {
    if !matches!(command, BC | LOAD) {
        return None;
    }
    let kind = fields.get("type").and_then(Value::as_str)?;
    let timed = crate::thermal_form::timed(fields) || fields.get("amplitude").and_then(Value::as_str).is_some_and(|s| !s.is_empty());
    let compatible = |p: &Procedure| {
        if timed && !matches!(p, Procedure::HeatTransfer { transient: Some(_) } | Procedure::ExplicitDynamic(_)) {
            return false;
        }
        match (command, kind) {
            (BC, "temperature") | (LOAD, "surface_flux" | "solar_flux" | "convection" | "radiation" | "heat_source") => p.is_thermal(),
            (LOAD, "temperature" | "temperature_field") => {
                matches!(p, Procedure::Static {} | Procedure::Buckle { .. } | Procedure::NonlinearStatic(_) | Procedure::ExplicitDynamic(_))
            }
            (BC, "magnetic_potential") | (LOAD, "current_density") => p.is_magnetostatic(),
            (BC, "perfect_conductor" | "conductor") => matches!(p, Procedure::Cavity { .. } | Procedure::Driven { .. }),
            (BC, "waveguide_port" | "absorbing" | "matched_layer") | (LOAD, "dipole" | "plane_wave") => matches!(p, Procedure::Driven { .. }),
            (BC, _) => p.is_structural(),
            _ => p.is_structural() && !matches!(p, Procedure::Frequency { .. }),
        }
    };
    Some(model.steps().iter().filter(|s| compatible(&s.procedure)).map(|s| s.name.clone()).collect())
}

/// Reconsider the default only when the kind or time history changes. In particular, clearing
/// the step in the form must stick while the user changes the region or value.
pub fn preselect(model: &Model, command: &str, fields: &mut Map<String, Value>) {
    let Some(steps) = choices(model, command, fields) else { return };
    if let [only] = steps.as_slice() {
        fields.insert("activate_in".into(), Value::String(only.clone()));
    } else if fields.get("activate_in").and_then(Value::as_str).is_some_and(|n| !steps.iter().any(|s| s == n)) {
        fields.remove("activate_in");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ModelApp, browser::Def, describe};
    use fieldcraft_engine::Session;
    use serde_json::json;

    fn bars() -> ModelApp {
        let mut app = ModelApp::new(Session::default());
        let mut script: Value = serde_json::from_str(include_str!("../../../examples/thermal-bars/recipe.json")).unwrap();
        script.as_array_mut().unwrap().pop(); // Stop just before solving.
        app.run_script(&script).unwrap();
        app
    }

    #[test]
    fn solar_and_timed_films_offer_only_transient_steps() {
        let mut app = bars();
        app.run(
            "model.step.create",
            json!({"name":"Day","procedure":{"type":"heat_transfer",
            "transient":{"end_time":86400,"increment":3600,"initial_temperature":20}}}),
        )
        .unwrap();
        let mut solar = json!({"type":"solar_flux","name":"Sun","set":"Interface-A","absorptivity":0.8,
            "profile":{"type":"periodic","flux":800}});
        crate::thermal_form::load_changed(LOAD, &Map::new(), solar.as_object_mut().unwrap(), &Default::default());
        assert_eq!(solar["profile"]["duration"], 43200.);
        assert_eq!(solar["profile"]["period"], 86400.);
        for definition in [
            solar,
            json!({"type":"convection","name":"Air","set":"Interface-B","sink":20,
            "law":{"type":"time","points":[[0,10],[3600,20]]}}),
        ] {
            app.open_form(LOAD, definition);
            assert_eq!(app.dialog_params().unwrap().1["activate_in"], "Day");
            app.run_dialog().unwrap();
        }
    }

    fn temperature(set: &str) -> Value {
        json!({"name":"Test","type":"temperature","target":{"set":set},"value":200})
    }

    #[test]
    fn prescribed_temperature_heats_the_twelve_selected_faces_and_reverses_the_transfer() {
        let mut app = bars();
        let faces: Vec<_> =
            [43, 83, 123, 163].into_iter().flat_map(|first| first..first + 3).map(|element| json!({"element":element, "face":3})).collect();
        app.run("model.set.create", json!({"name":"Patch","faces": faces})).unwrap();
        app.open_form(BC, temperature("Patch"));
        assert_eq!(app.dialog_params().unwrap().1["activate_in"], "Thermique");
        app.run_dialog().unwrap();
        let kind = Def::BoundaryCondition;
        let rows = describe::rows(&app.session.model, kind, "Test", app.session.units()).unwrap();
        assert!(rows.contains(&("Type".into(), "Prescribed temperature".into())));
        assert!(rows.contains(&("Activity".into(), "Active in Thermique".into())));
        let heat = app.run("solve.heat", json!({"step":"Thermique"})).unwrap();
        assert!(heat["heat_flows"]["transfers"][0]["power_a_to_b"].as_f64().unwrap() < 0.0, "{heat}");
        let probe = app.run("solve.probe", json!({"step":"Thermique", "at":[[0.125,0,0]]})).unwrap();
        assert!((probe["nodes"][0]["temperature"].as_f64().unwrap() - 200.0).abs() < 1e-8, "{probe}");
        app.run("model.step.activate", json!({"step":"Thermique","boundary_conditions":["Test"],"active":false})).unwrap();
        app.open_form("model.boundary_condition.edit", temperature("Patch"));
        app.run_dialog().unwrap();
        assert_eq!(kind.activity(&app.session.model, "Test"), "Inactive");
    }

    #[test]
    fn heat_and_expansion_use_different_steps_and_ambiguous_choices_stay_inactive() {
        let mut app = bars();
        app.open_form(LOAD, temperature("Chaud"));
        assert!(app.dialog_params().unwrap().1.get("activate_in").is_none());
        app.run("model.step.create", json!({"name":"Stress","procedure":{"type":"static"}})).unwrap();
        app.open_form(LOAD, temperature("Chaud"));
        app.run_dialog().unwrap();
        assert_eq!(Def::Load.activity(&app.session.model, "Test"), "Active in Stress");
        let rows = describe::rows(&app.session.model, Def::Load, "Test", app.session.units()).unwrap();
        assert!(rows.contains(&("Type".into(), "Thermal expansion temperature".into())));
        let power = json!({"name":"Power","type":"heat_source","set":"Barre-A","power":100});
        app.open_form(LOAD, power.clone());
        app.run_dialog().unwrap();
        assert_eq!(Def::Load.activity(&app.session.model, "Power"), "Active in Thermique");
        app.run("model.step.create", json!({"name":"Heat_2","procedure":{"type":"heat_transfer"}})).unwrap();
        app.open_form(BC, temperature("Interface-A"));
        app.run_dialog().unwrap();
        assert_eq!(Def::BoundaryCondition.activity(&app.session.model, "Test"), "Inactive");
        let mut fields = power.as_object().unwrap().clone();
        fields.insert("activate_in".into(), json!("Thermique"));
        fields.insert("type".into(), json!("temperature"));
        preselect(&app.session.model, LOAD, &mut fields);
        assert_eq!(fields.get("activate_in"), Some(&json!("Stress")));
        fields.insert("type".into(), json!("temperature_field"));
        assert_eq!(choices(&app.session.model, LOAD, &fields).unwrap(), ["Stress"]);
        fields.insert("type".into(), json!("heat_source"));
        preselect(&app.session.model, LOAD, &mut fields);
        assert!(!fields.contains_key("activate_in"));
    }
}
