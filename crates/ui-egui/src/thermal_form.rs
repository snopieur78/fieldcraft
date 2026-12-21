//! Thermal interface editors. Only inputs for the selected law reach the command.
use fieldcraft_engine::Session;
use fieldcraft_model::{
    DisplaySystem, ThermalCoupling,
    units::{Quantity as Q, format_number},
};
use serde_json::{Map, Value, json};
use solidcraft_ui_kit as kit;

type Fields = Map<String, Value>;

fn conductive(id: &str) -> bool {
    matches!(id, "interaction.thermal" | "interaction.thermal.edit")
}

pub fn enclosure(id: &str) -> bool {
    matches!(id, "interaction.enclosure" | "interaction.enclosure.edit")
}

pub fn active(id: &str) -> bool {
    conductive(id) || matches!(id, "interaction.thermal.radiative" | "interaction.thermal.radiative.edit")
}

/// Filter explicit mesh groups by the members the command consumes. Geometry
/// may still be unmeshed, so keep its potential regions until model resolution.
pub fn accepts_group(id: &str, fields: &Fields) -> impl Fn(&fieldcraft_model::Set) -> bool + use<> {
    use fieldcraft_model::Entity;
    let heat = matches!(id, "model.load.create" | "model.load.edit") && is(fields, "type", "heat_source");
    let coupling =
        enclosure(id) || active(id) || (load_form(id) && matches!(fields.get("type").and_then(Value::as_str), Some("convection" | "solar_flux")));
    move |group| {
        (!heat && !coupling)
            || (heat && !group.elements.is_empty())
            || (coupling && !group.faces.is_empty())
            || group.geometry.iter().any(|g| matches!(g.entity, Entity::Body | Entity::Face(_)))
    }
}

fn is(fields: &Fields, key: &str, value: &str) -> bool {
    fields.get(key).and_then(Value::as_str) == Some(value)
}

fn load_form(id: &str) -> bool {
    matches!(id, "model.load.create" | "model.load.edit")
}

fn mode<'a>(f: &'a Fields, key: &str) -> &'a str {
    f.get(key).and_then(|v| v.get("type")).and_then(Value::as_str).unwrap_or("constant")
}

pub fn timed(f: &Fields) -> bool {
    (is(f, "type", "convection") && matches!(mode(f, "law"), "time" | "time_temperature"))
        || (is(f, "type", "solar_flux") && mode(f, "profile") != "constant")
}

pub fn load_waits(id: &str, f: &Fields) -> Option<&'static str> {
    if !load_form(id) {
        return None;
    }
    if is(f, "type", "convection") && mode(f, "law") == "constant" && f.get("film").is_none_or(Value::is_null) {
        return Some("Enter a positive film coefficient.");
    }
    None
}

/// Drop stale input on a law change. Never reinterpret a temperature column as time.
pub fn load_changed(id: &str, old: &Fields, f: &mut Fields, units: &DisplaySystem) {
    if !load_form(id) {
        return;
    }
    if is(f, "type", "convection") {
        if mode(f, "law") != "constant" {
            f.remove("film");
        }
        if mode(old, "law") != mode(f, "law")
            && let Some(law) = f.get_mut("law").and_then(Value::as_object_mut)
        {
            law.remove("points");
        }
        f.remove("amplitude");
    } else if is(f, "type", "solar_flux") {
        f.remove("amplitude");
        if mode(old, "profile") != "periodic"
            && mode(f, "profile") == "periodic"
            && let Some(profile) = f.get_mut("profile").and_then(Value::as_object_mut)
        {
            for (key, value) in [("period", "24 h"), ("start", "6 h"), ("duration", "12 h")] {
                if let Ok(x) = Q::Time.parse(value, units).and_then(|s| units.express(Q::Time, s)) {
                    profile.insert(key.into(), json!(x));
                }
            }
        }
    }
}

fn daylight_hours(f: &Fields, units: &DisplaySystem) -> Option<String> {
    let profile = f.get("profile")?;
    let hour = units.express(Q::Time, Q::Time.parse("1 h", units).ok()?).ok()?;
    let hours = |key: &str| Some(format_number(profile.get(key)?.as_f64()? / hour));
    Some(format!("Starts at {} h for {} h every {} h.", hours("start")?, hours("duration")?, hours("period")?))
}

pub fn load_note(ui: &mut egui::Ui, id: &str, f: &Fields, units: &DisplaySystem) {
    if !load_form(id) {
        return;
    }
    let note = |ui: &mut egui::Ui, text: &str| {
        kit::status_line(ui, text, kit::StatusTone::Dim);
    };
    if is(f, "type", "convection") {
        match mode(f, "law") {
            "mcadams" => note(ui, "h = α × |ΔT / 1 K|^n. Heat flows from hot to cold."),
            "time_temperature" => note(ui, "Repeat the same increasing temperatures at each time. Use at least two times and two temperatures."),
            "time" | "temperature" => note(ui, "Use at least two increasing rows. Values between rows are interpolated linearly."),
            _ => {}
        }
    } else if is(f, "type", "solar_flux") {
        if let Some((a, g)) = f.get("absorptivity").and_then(Value::as_f64).zip(f.get("profile").and_then(|v| v.get("flux")).and_then(Value::as_f64))
        {
            note(ui, &format!("Absorbed flux   {} {}", format_number(a * g), units.symbol(Q::HeatFlux)));
        }
        if mode(f, "profile") == "periodic" {
            if let Some(hours) = daylight_hours(f, units) {
                note(ui, &hours);
            }
            note(ui, "Flux is zero outside daylight.");
        }
    }
    if timed(f) {
        note(ui, "Requires a transient heat transfer step.");
    }
}

pub fn hidden(id: &str, fields: &Fields) -> Vec<&'static str> {
    if load_form(id) && is(fields, "type", "convection") {
        return if mode(fields, "law") == "constant" { vec!["amplitude"] } else { vec!["amplitude", "film"] };
    }
    if load_form(id) && is(fields, "type", "solar_flux") {
        return vec!["amplitude"];
    }
    if !active(id) {
        return Vec::new();
    }
    let mut keys = vec!["max_gap"];
    if conductive(id) {
        if is(fields, "law", "layer") {
            keys.push("conductance");
            if !is(fields, "thickness_mode", "manual") {
                keys.push("thickness");
            }
            keys.push(if is(fields, "conductivity_mode", "table") { "conductivity" } else { "conductivity_table" });
        } else {
            keys.extend(["thickness_mode", "thickness", "conductivity_mode", "conductivity", "conductivity_table"]);
        }
    }
    keys
}

/// Infer selectors for saved definitions and old scripts before filling defaults.
pub fn prepare(id: &str, mut params: Value) -> Value {
    if let Some(fields) = params.as_object_mut() {
        normalize(id, fields);
    }
    params
}

pub fn normalize(id: &str, fields: &mut Fields) {
    if !active(id) {
        return;
    }
    if conductive(id) {
        let auto = fields.remove("from_geometry") == Some(Value::Bool(true));
        let layer = auto || ["thickness_mode", "thickness", "conductivity", "conductivity_table"].iter().any(|k| fields.contains_key(*k));
        fields.entry("law").or_insert_with(|| json!(if layer { "layer" } else { "direct" }));
        if is(fields, "law", "layer") {
            let manual = fields.contains_key("thickness") && !auto;
            let table = fields.contains_key("conductivity_table");
            fields.entry("thickness_mode").or_insert_with(|| json!(if manual { "manual" } else { "geometry" }));
            fields.entry("conductivity_mode").or_insert_with(|| json!(if table { "table" } else { "constant" }));
        }
    }
    for key in hidden(id, fields) {
        fields.remove(key);
    }
}

#[derive(Clone)]
struct Measurement {
    revision: u64,
    a: String,
    b: String,
    gap: Result<f64, String>,
}

fn measure(ui: &egui::Ui, key: egui::Id, session: &Session, f: &Fields) -> Option<Result<f64, String>> {
    let a = f.get("surface_a")?.as_str()?;
    let b = f.get("surface_b")?.as_str()?;
    let revision = session.revision();
    if let Some(old) = ui.data(|d| d.get_temp::<Measurement>(key))
        && old.revision == revision
        && old.a == a
        && old.b == b
    {
        return Some(old.gap);
    }
    let gap = session.thermal_gap(a, b);
    ui.data_mut(|d| d.insert_temp(key, Measurement { revision, a: a.into(), b: b.into(), gap: gap.clone() }));
    Some(gap)
}

pub struct Preview {
    gap: String,
    derived: Option<String>,
    pub waits: Option<&'static str>,
    warning: Option<String>,
}

fn shown(units: &DisplaySystem, q: Q, si: Option<f64>) -> String {
    si.filter(|v| v.is_finite())
        .and_then(|v| units.shown(q, v).ok())
        .map_or_else(|| "—".into(), |(v, u)| format!("{} {}", format_number(v), u.symbol()))
}

impl Preview {
    pub fn new(ui: &egui::Ui, key: egui::Id, session: &Session, id: &str, f: &Fields) -> Option<Self> {
        if !active(id) {
            return None;
        }
        let units = session.units();
        let measured = measure(ui, key.with("gap"), session, f);
        let gap = measured.as_ref().and_then(|r| r.as_ref().ok()).copied();
        let warning = measured.and_then(Result::err);
        let mut result = Self { gap: shown(units, Q::Length, gap), derived: None, waits: None, warning };
        let number = |k: &str| f.get(k)?.as_f64().filter(|v| *v > 0. && v.is_finite());
        if !conductive(id) {
            let effective = number("emissivity_a").zip(number("emissivity_b")).and_then(|(a, b)| ThermalCoupling::effective_emissivity(a, b));
            result.derived = Some(format!("Effective emissivity   {}", effective.map_or_else(|| "—".into(), format_number)));
        } else if !is(f, "law", "layer") {
            result.waits = number("conductance").is_none().then_some("Enter a positive direct conductance.");
        } else {
            let e = if is(f, "thickness_mode", "manual") { number("thickness").and_then(|v| units.to_si(Q::Length, v).ok()) } else { gap };
            if e == Some(0.) {
                result.waits = Some("Coincident faces need a user-defined thickness or direct conductance.");
            } else if e.is_none() {
                result.waits = Some(if is(f, "thickness_mode", "manual") {
                    "Enter a positive layer thickness."
                } else {
                    "Choose two opposing meshed surfaces or define the thickness."
                });
            }
            if is(f, "conductivity_mode", "table") {
                if f.get("conductivity_table").and_then(Value::as_str).is_none_or(str::is_empty) {
                    result.waits.get_or_insert("Select a conductivity table.");
                }
            } else {
                let k = number("conductivity").and_then(|v| units.to_si(Q::ThermalConductivity, v).ok());
                if k.is_none() {
                    result.waits.get_or_insert("Enter a positive conductivity.");
                }
                let h = k.zip(e.filter(|v| *v > 0.)).map(|(k, e)| k / e);
                result.derived = Some(format!("Calculated conductance   {}", shown(units, Q::HeatTransferCoefficient, h)));
            }
        }
        Some(result)
    }

    pub fn distance(&self, ui: &mut egui::Ui) {
        kit::status_line(ui, &format!("Geometric gap   {}", self.gap), kit::StatusTone::Dim);
        if let Some(warning) = &self.warning {
            kit::status_line(ui, warning, kit::StatusTone::Error);
        }
    }

    pub fn coefficient(&self, ui: &mut egui::Ui) {
        if let Some(text) = &self.derived {
            kit::status_line(ui, text, kit::StatusTone::Dim);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ModelApp, browser::Def};

    #[test]
    fn daylight_summary_uses_hours_even_with_millisecond_inputs() {
        let mut s = Session::default();
        s.execute("model.units", &json!({"system":"mm-kg-ms-kN-GPa"})).unwrap();
        let mut inputs = json!({"type":"solar_flux","profile":{"type":"periodic"}});
        let fields = inputs.as_object_mut().unwrap();
        let units = s.units();
        load_changed("model.load.create", &Map::new(), fields, units);
        assert_eq!(daylight_hours(fields, units).as_deref(), Some("Starts at 6 h for 12 h every 24 h."));
    }

    #[test]
    fn only_the_active_law_and_inputs_are_submitted() {
        let id = "interaction.thermal.edit";
        let mut p = prepare(id, json!({"thickness":0.02,"conductivity_table":"Air","max_gap":0.001}));
        assert_eq!(p, json!({"law":"layer","thickness_mode":"manual","thickness":0.02,"conductivity_mode":"table","conductivity_table":"Air"}));
        let f = p.as_object_mut().unwrap();
        assert!(hidden(id, f).contains(&"conductivity"));
        assert!(!hidden(id, f).contains(&"conductivity_table"));
        f.insert("thickness_mode".into(), json!("geometry"));
        f.insert("conductivity_mode".into(), json!("constant"));
        f.insert("conductivity".into(), json!(0.02));
        normalize(id, f);
        assert!(hidden(id, f).contains(&"thickness") && hidden(id, f).contains(&"conductivity_table"));
        assert!(!f.contains_key("thickness") && !f.contains_key("conductivity_table"));
        f.insert("law".into(), json!("direct"));
        f.insert("conductance".into(), json!(10.));
        normalize(id, f);
        assert!(hidden(id, f).contains(&"conductivity_mode"));
        assert_eq!(p, json!({"law":"direct","conductance":10.}));
        p["law"] = json!("layer");
        assert_eq!(prepare(id, p), json!({"law":"layer","thickness_mode":"geometry","conductivity_mode":"constant"}));
    }

    #[test]
    fn thermal_overlay_follows_both_sets_and_the_live_editor() {
        let mut app = ModelApp::new(Session::default());
        let mut script: Value = serde_json::from_str(include_str!("../../../tests/oracle/thermal-gap/recipe.json")).unwrap();
        script.as_array_mut().unwrap().pop();
        app.run_script(&script).unwrap();
        let triangles = |app: &mut ModelApp| app.overlay().1.tris.len();
        app.select_definition(None);
        let empty = triangles(&mut app);
        let mut both = empty;
        for side in ["LowerGap", "UpperGap"] {
            app.select_definition(Some((Def::Set, side.into())));
            let one = triangles(&mut app);
            assert!(one > empty);
            both += one - empty;
        }
        for (def, name) in [(Def::ThermalCoupling, "Gap"), (Def::RadiativeThermalCoupling, "Radiation")] {
            app.select_definition(Some((def, name.into())));
            assert_eq!(app.selected_sets(), ["LowerGap", "UpperGap"]);
            assert_eq!(triangles(&mut app), both);
            app.select_definition(None);
            assert_eq!(triangles(&mut app), empty);
        }
        let (cmd, params) = Def::ThermalCoupling.edit(&app.session.model, "Gap", app.session.units()).unwrap();
        assert_eq!(params["thickness_mode"], "geometry");
        assert_eq!(params["conductivity_mode"], "table");
        assert!(params.get("from_geometry").is_none());
        app.open_form(&cmd, params.clone());
        assert_eq!(triangles(&mut app), both);
        let key = app.overlay().0;
        app.dialog.as_mut().unwrap().text = json!({"surface_a":"LowerEnd","surface_b":"UpperGap"}).to_string();
        assert_eq!(app.selected_sets(), ["LowerEnd", "UpperGap"]);
        assert_ne!(app.overlay().0, key);
        app.dialog = None;
        app.run(&cmd, params).unwrap();
        assert!(app.session.model.thermal_coupling("Gap").unwrap().from_geometry);
    }
}
