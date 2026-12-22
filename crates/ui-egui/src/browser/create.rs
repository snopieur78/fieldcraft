//! Browser folders open ordinary command forms. Nothing is committed until Apply.
use super::*;
use fieldcraft_engine::catalogue;

const THERMAL: &[&str] = &["interaction.thermal", "interaction.thermal.radiative", "interaction.enclosure", "interaction.tie"];

fn entries(key: &str, scoped: bool) -> Vec<&'static str> {
    let thermal = |panel| catalogue::tab_entries(catalogue::Tab::Loads).iter().filter(move |c| c.panel == panel).map(|c| c.id);
    match (key, scoped) {
        ("bcs", true) => thermal("Thermal BCs").collect(),
        ("loads", true) => thermal("Thermal Loads").collect(),
        ("loads", false) => thermal("Thermal Loads")
            .chain(thermal("Thermal BCs"))
            .chain(["model.load.create", "model.boundary_condition.create", "model.initial_field.map"])
            .collect(),
        ("interactions", true) => THERMAL.to_vec(),
        ("interactions", false) => THERMAL
            .iter()
            .copied()
            .chain([
                "model.conductivity_table.create",
                "interaction.bond",
                "interaction.contact.general",
                "interaction.contact.pair",
                "model.reference_point.create",
                "model.coupling.create",
                "model.spring.create",
                "model.connector.create",
                "model.mass.create",
                "interaction.rigid_wall",
            ])
            .collect(),
        ("sets", _) => vec!["model.set.create", "interaction.enclosure.surface"],
        ("materials", _) => vec!["model.material.create", "model.material.library.add"],
        ("sections", _) => vec!["model.section.create"],
        ("steps", _) => vec!["model.step.create", "model.step.heat", "model.step.activate"],
        ("fluids", _) => vec!["model.fluid_domain.create", "model.fluid_region.create"],
        _ => vec![],
    }
}

fn action(app: &ModelApp, id: &str) -> kit::Item {
    let entry = catalogue::find(id);
    let label = match id {
        "model.set.create" => "New Element Group",
        "model.load.create" => "New Load",
        "model.boundary_condition.create" => "New Boundary Condition",
        "model.step.create" => "New Step",
        "model.step.heat" => "New Heat Transfer Step",
        "model.material.create" => "New Material",
        "model.section.create" => "New Section",
        _ => entry.map_or_else(|| crate::command_label(id), |c| c.label),
    };
    let missing = app.unavailable(id);
    let tip = missing.as_ref().map(ToString::to_string).or_else(|| entry.map(|e| e.tooltip()));
    kit::Item { tip, ..kit::Item::action(id, &format!("{label}…"), entry.map_or("", |c| c.id)).on(missing.is_none()) }
}

pub(super) fn context(app: &ModelApp, response: &egui::Response, key: &str, step: Option<&str>, tree: &mut Tree) {
    if !kit::Menu::context_active(response) {
        return;
    }
    let choices = entries(key, step.is_some());
    let mut menu = Vec::new();
    let mut last = None;
    for &id in &choices {
        let panel = catalogue::find(id).map(|c| c.panel);
        if key == "loads" && step.is_none() && last != panel && matches!(last, Some("Thermal Loads" | "Thermal BCs")) {
            menu.push(kit::Item::sep());
        }
        menu.push(action(app, id));
        last = panel;
    }
    if let Some(picked) = kit::Menu::context_items(response, &menu)
        && let Some(&command) = choices.iter().find(|&&id| id == picked.id)
    {
        tree.actions.push(Act::Create(command, step.map(str::to_owned)));
    }
}

pub(super) fn start(app: &mut ModelApp, command: &str, step: Option<&str>) {
    if command == "model.set.create" {
        if !app.pick.selection.is_empty() {
            if let Err(e) = app.create_set_from_selection() {
                app.set_status(e, true);
            }
            return;
        }
        app.pick.filter = crate::selection::Filter::Elements;
    }
    if app.start(command).is_err() {
        return;
    }
    if let Some(step) = step
        && let Some(dialog) = app.dialog.as_mut()
        && let Ok(mut params) = serde_json::from_str::<Value>(&dialog.text)
        && let Some(fields) = params.as_object_mut()
        && crate::activation::choices(&app.session.model, dialog.command, fields).is_some_and(|steps| steps.iter().any(|name| name == step))
    {
        fields.insert("activate_in".into(), json!(step));
        dialog.text = params.to_string();
    }
}
