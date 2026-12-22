//! Step rows link to existing definitions. Steps explicitly own load and BC
//! membership. Interaction definitions are shared by compatible procedures.
use super::*;
use fieldcraft_model::{Procedure, Step};

fn applies(kind: Def, procedure: &Procedure) -> bool {
    let structural = procedure.is_structural() && !matches!(procedure, Procedure::ExplicitDynamic(_));
    match kind {
        Def::ThermalCoupling | Def::RadiativeThermalCoupling | Def::RadiativeEnclosure => procedure.is_thermal(),
        Def::Tie => structural || procedure.is_thermal(),
        Def::Contact => matches!(procedure, Procedure::ExplicitDynamic(_) | Procedure::NonlinearStatic(_)),
        Def::Bond => matches!(procedure, Procedure::Static {}),
        Def::Coupling | Def::Spring | Def::Connector => structural,
        Def::Mass => structural && !matches!(procedure, Procedure::Static {} | Procedure::NonlinearStatic(_)),
        // Reference points and tables are inputs, not interactions.
        _ => false,
    }
}

fn members(m: &Model, step: &Step) -> [Vec<Item>; 3] {
    let mut interactions = vec![];
    for &kind in INTERACTIONS {
        if applies(kind, &step.procedure) {
            for name in kind.names(m) {
                interactions.push(Item::def(m, kind, &name, Some("Shared".into())));
            }
        }
    }
    if let Procedure::ExplicitDynamic(settings) = &step.procedure {
        for (index, wall) in settings.rigid_walls.iter().enumerate() {
            let target = Target::RigidWall { step: step.name.clone(), index };
            interactions.push(Item::new(target, "interaction.rigid_wall", format!("Rigid wall on {}", wall.set), None));
        }
    }
    let mut bcs: Vec<_> = step.boundary_conditions.iter().map(|name| Item::def(m, Def::BoundaryCondition, name, None)).collect();
    let mut loads = vec![];
    for name in &step.loads {
        let item = Item::def(m, Def::Load, name, None);
        if m.load(name).is_some_and(|l| crate::thermal_form::exchange_bc(l.kind())) {
            bcs.push(item);
        } else {
            loads.push(item);
        }
    }
    [interactions, bcs, loads]
}

pub(super) fn key(name: &str) -> String {
    format!("step/{name}")
}

pub(super) fn draw(app: &mut ModelApp, ui: &mut egui::Ui, tree: &mut Tree, item: Item) {
    let name = &item.label;
    let open = app.tree_open.contains(&key(name));
    let id = egui::Id::unique(("fc_row_item", &item.target));
    let row = Row { depth: 2, icon: Some(item.icon), label: name, fold: Some(open), ..Default::default() };
    item_row(app, ui, id, row, item.target, tree);
    if !open {
        return;
    }
    let m = &app.session.model;
    let Some(step) = m.step(name) else { return };
    let thermal = step.procedure.is_thermal();
    let headings = [
        ("interactions", "Interactions", "interaction.thermal"),
        ("bcs", if ui.available_width() < 258.0 { "BCs" } else { "Boundary Conditions" }, "model.boundary_condition.create"),
        ("loads", "Loads", "model.load.create"),
    ];
    for ((section, label, icon), children) in headings.into_iter().zip(members(m, step)) {
        // Sections start expanded. Fold state and widget IDs are scoped by
        // step, including when two steps use the same definition.
        let fold = format!("step-{section}/{name}");
        let expanded = !app.tree_open.contains(&fold);
        let row = Row {
            depth: 3,
            label,
            icon: Some(icon),
            fold: (!children.is_empty()).then_some(expanded),
            dim: children.is_empty(),
            note: Some(children.len().to_string()),
            ..Default::default()
        };
        let r = draw_row(app, ui, id.with(section), &row, tree);
        if thermal && let Some(resp) = &r.response {
            create::context(app, resp, section, Some(name), tree);
        }
        if !children.is_empty() && (r.fold || r.clicked) {
            tree.actions.push(Act::Fold(fold));
        }
        if expanded {
            for child in children {
                let row = Row { depth: 4, icon: Some(child.icon), moves: child.moves, label: &child.label, note: child.note, ..Default::default() };
                item_row(app, ui, id.with((section, &child.target)), row, child.target, tree);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fieldcraft_engine::Session;

    fn bars() -> ModelApp {
        let mut app = ModelApp::new(Session::default());
        let mut script: Value = serde_json::from_str(include_str!("../../../../examples/thermal-bars/recipe.json")).unwrap();
        script.as_array_mut().unwrap().pop();
        app.run_script(&script).unwrap();
        app.run("model.step.create", json!({"name":"Other","procedure":{"type":"heat_transfer"}})).unwrap();
        app
    }

    fn labels(app: &ModelApp, name: &str) -> [Vec<String>; 3] {
        let m = &app.session.model;
        members(m, m.step(name).unwrap()).map(|v| v.into_iter().map(|item| item.label).collect())
    }

    #[test]
    fn step_links_follow_activation_and_shared_thermal_interactions() {
        let mut app = bars();
        app.run("model.load.create", json!({"name":"Air","set":"Interface-A","type":"convection","film":100,"sink":20,"activate_in":"Thermique"}))
            .unwrap();
        app.run(
            "model.load.create",
            json!({"name":"Space","set":"Interface-B","type":"radiation","emissivity":0.8,"ambient":10,"activate_in":"Other"}),
        )
        .unwrap();
        app.run("model.load.create", json!({"name":"Source","set":"Barre-A","type":"heat_source","power":100,"activate_in":"Other"})).unwrap();
        let [interactions, bcs, loads] = labels(&app, "Thermique");
        assert_eq!(interactions, ["Jonction"]);
        assert_eq!(bcs, ["Chaud", "Froid", "Air"]);
        assert!(loads.is_empty());
        let [shared, other_bc, other_load] = labels(&app, "Other");
        assert_eq!(shared, interactions);
        assert_eq!(other_bc, ["Space"]);
        assert_eq!(other_load, ["Source"]);
        app.run("model.step.activate", json!({"step":"Thermique","loads":["Air"],"active":false})).unwrap();
        assert_eq!(labels(&app, "Thermique")[1], ["Chaud", "Froid"]);
        assert!(app.session.model.load("Air").is_some());
        app.run("model.step.create", json!({"name":"Stress","procedure":{"type":"static"}})).unwrap();
        assert!(labels(&app, "Stress")[0].is_empty());
    }

    #[test]
    fn thermal_shortcuts_open_the_right_form_and_preselect_the_clicked_step() {
        let mut app = bars();
        for (id, kind) in [
            ("model.load.heat_source", "heat_source"),
            ("model.load.surface_flux", "surface_flux"),
            ("model.load.solar_flux", "solar_flux"),
            ("model.boundary_condition.temperature", "temperature"),
            ("model.boundary_condition.convection", "convection"),
            ("model.boundary_condition.radiation", "radiation"),
        ] {
            create::start(&mut app, id, Some("Other"));
            let d = app.dialog.as_ref().unwrap();
            let entry = crate::thermal_form::thermal_entry(d).unwrap();
            assert_eq!(entry.panel, if id.starts_with("model.load.") { "Thermal Loads" } else { "Thermal BCs" });
            assert_eq!(crate::context::form_title(d).unwrap(), format!("New {}", entry.label));
            let (command, p) = app.dialog_params().unwrap();
            assert_eq!(p["type"], kind);
            assert_eq!(p["activate_in"], "Other", "{p}");
            assert_eq!(command, if kind == "temperature" { "model.boundary_condition.create" } else { "model.load.create" });
            app.close_dialog();
        }
    }

    #[test]
    fn grouped_step_rows_render_with_stable_identity() {
        let mut app = bars();
        app.tree_open.extend(["steps".to_string(), "loads".into(), "interactions".into(), key("Thermique"), key("Other")]);
        let nodes = super::super::tests::drawn_nodes(&mut app);
        assert!(nodes.iter().any(|s| s == "steps"));
        let rows = super::super::tests::row_texts();
        assert!(rows.iter().any(|r| matches!(r.as_str(), "BCs" | "Boundary Conditions")));
        for name in ["Loads", "Jonction", "Chaud", "Other"] {
            assert!(rows.iter().any(|r| r == name), "{name}: {rows:?}");
        }
    }
}
