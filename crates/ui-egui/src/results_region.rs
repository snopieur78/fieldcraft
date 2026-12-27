//! Removable Results-only controls and the cached skin used by the plot and picker.
//! No second collection of model groups and no change to the modelling workspace.
use crate::selection::Index;
use fieldcraft_engine::Session;
use fieldcraft_render::DisplayMesh;
use serde_json::{Value, json};
use solidcraft_ui_kit::{self as kit, BackingTooltipExt as _};
use std::sync::Arc;

pub(crate) type Key = (Vec<String>, bool);

pub(crate) fn key(s: &Session) -> Option<Key> {
    s.result_region().map(|r| (r.sets.clone(), r.local))
}

pub(crate) struct Cache {
    revision: u64,
    sets: Vec<String>,
    pub mesh: DisplayMesh,
    pub index: Arc<Index>,
}

impl Cache {
    pub fn update(slot: &mut Option<Self>, s: &Session, revision: u64, region: Option<&Key>) {
        let Some((sets, _)) = region else {
            *slot = None;
            return;
        };
        if slot.as_ref().is_some_and(|c| c.revision == revision && c.sets == *sets) {
            return;
        }
        *slot = s.region_display_with_hidden().map(|(mesh, hidden)| Self {
            revision,
            sets: sets.clone(),
            index: Arc::new(Index::new(&s.model, &mesh, &hidden)),
            mesh,
        });
    }
}

/// Match only tags filled by elements. A sheet's face can be a region,
/// while the same face on a solid is just its skin. Scan tags once per
/// open menu, rather than resolving every group against the whole mesh.
fn candidates(m: &fieldcraft_model::Model) -> impl Iterator<Item = &String> {
    let c = m.classification();
    let mut regions = std::collections::BTreeSet::new();
    if m.sets().values().any(|set| set.elements.is_empty() && !set.geometry.is_empty()) {
        for tag in c.elements().values().filter_map(|tags| tags.region) {
            if let Some(region) = c.entity(tag) {
                regions.insert(region);
            }
        }
    }
    m.sets().iter().filter_map(move |(name, set)| {
        let eligible = !set.elements.is_empty()
            || set
                .geometry
                .iter()
                .any(|g| regions.iter().any(|tag| if g.entity == fieldcraft_model::Entity::Body { g.body == tag.body } else { g.selects(tag) }));
        (eligible && set.stale.is_none()).then_some(name)
    })
}

pub(crate) fn controls(app: &mut crate::ModelApp, ui: &mut egui::Ui) {
    let s = &app.session;
    if !s.supports_result_region() {
        return;
    }
    let current = s.result_region();
    let mut groups = current.map(|r| r.sets.clone()).unwrap_or_default();
    let local = current.is_none_or(|r| r.local);
    let mut changed = false;
    let label = match groups.as_slice() {
        [] => "Region".to_string(),
        [name] => format!("Region · {name}"),
        many => format!("Region · {} groups", many.len()),
    };
    let menu = kit::bounded_dropdown_menu(ui, "fc_results_region", &label, ui.available_width(), |ui| {
        if ui.selectable_label(groups.is_empty(), "Entire model").clicked() {
            groups.clear();
            changed = true;
        }
        ui.separator();
        let mut found = false;
        for name in candidates(&s.model) {
            found = true;
            let mut selected = groups.contains(name);
            if kit::checkbox(ui, name, &mut selected).backing_on_hover_text(name).changed() {
                if selected {
                    groups.push(name.clone());
                } else {
                    groups.retain(|n| n != name);
                }
                changed = true;
            }
        }
        if !found {
            kit::status_line(ui, "No element groups", kit::StatusTone::Dim);
        }
    })
    .backing_on_hover_text(format!("{label} — Check groups to isolate their combined elements. Face-only and node-only sets have no elements."));
    app.place("study:region", menu.rect);
    if changed {
        let _ = app.run("results.region", json!({"sets":groups,"range":if local{"visible"}else{"global"}}));
    }
}

pub(crate) fn range(s: &Session, ui: &mut egui::Ui, run: &mut Vec<(&'static str, Value)>) {
    if let Some(current) = s.result_region() {
        let mut local = current.local;
        let mut changed = false;
        let mut groups = current.sets.clone();
        kit::row(ui, "Range", |ui| {
            kit::bounded_dropdown_menu(ui, "fc_results_region_range", if local { "Visible" } else { "Global" }, ui.available_width(), |ui| {
                for (value, label) in [(true, "Visible"), (false, "Global")] {
                    if ui.selectable_label(local == value, label).clicked() {
                        local = value;
                        changed = true;
                    }
                }
            })
            .backing_on_hover_text("Automatic legend limits and extrema follow the region or the whole result. Manual limits still apply.");
        });
        kit::row(ui, "", |ui| {
            if kit::button(ui, "Show all", kit::Button::Normal)
                .backing_on_hover_text("Clear the result filter and keep ordinary body visibility")
                .clicked()
            {
                groups.clear();
                changed = true;
            }
        });
        if changed {
            run.push(("results.region", json!({"sets":groups,"range":if local{"visible"}else{"global"}})));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ModelApp, results};
    use fieldcraft_engine::catalogue::Workspace;
    use fieldcraft_model::Set;

    #[test]
    fn bars_change_range_and_restore_the_model() {
        let mut app = ModelApp::new(Session::default());
        let script: Value = serde_json::from_str(include_str!("../../../examples/thermal-bars/recipe.json")).unwrap();
        app.run_script(&script).unwrap();
        app.run("results.contour", json!({"step":"Thermique","field":"temperature"})).unwrap();
        assert_eq!(candidates(&app.session.model).map(String::as_str).collect::<Vec<_>>(), ["Barre-A", "Barre-B"]);
        for (sets, range, count, min, max) in [
            (vec!["Barre-A"], "visible", 99, 80., 100.),
            (vec!["Barre-B"], "visible", 275, 20., 40.),
            (vec!["Barre-B"], "global", 275, 20., 100.),
            (vec!["Barre-B", "Barre-A"], "visible", 374, 20., 100.),
            (vec![], "visible", 374, 20., 100.),
        ] {
            app.run("results.region", json!({"sets":sets,"range":range})).unwrap();
            let p = app.plot().unwrap();
            let c = p.contour.as_ref().unwrap();
            assert_eq!(p.display.nodes.len(), count);
            assert_eq!(app.drawn_bounds(), p.display.bounds);
            assert_eq!(p.node_position(1).is_none(), count == 275);
            assert!((c.min.1 - min).abs() < 1e-6 && (c.max.1 - max).abs() < 1e-6, "{:?}..{:?}", c.min, c.max);
            assert_eq!(app.display().nodes.len(), 374);
            app.ui.select_workspace(Workspace::Model);
            assert!(app.plot().is_none());
            app.ui.select_workspace(Workspace::Results);
            assert_eq!(app.plot().unwrap().display.nodes.len(), count);
        }
    }

    fn single(mut s: Session) -> ModelApp {
        let id = *s.model.elements().keys().next().unwrap();
        s.model.add_set("Cell", Set { elements: vec![id], ..Set::default() }).unwrap();
        ModelApp::new(s)
    }

    #[test]
    fn static_and_modal_plots_keep_the_same_region() {
        let mut app = single(results::tests::solved_cantilever());
        app.run("results.contour", json!({"step":"Load","field":"von_mises"})).unwrap();
        app.run("results.region", json!({"sets":["Cell"]})).unwrap();
        let p = app.plot().unwrap();
        assert!(p.contour.is_some());
        assert!(!p.display.tris.is_empty());
        assert!(p.display.tris.iter().all(|t| t.element == 1));
        // Shared edges belong only to the isolated element while the mask is active.
        let edges: Vec<_> = (1..=12).map(|edge| crate::selection::Item::Edge(fieldcraft_model::ElementEdge { element: 1, edge })).collect();
        app.with_picker(|picker| assert_eq!(picker.every_owner(edges.clone()), edges));
        app.run("results.modes", json!({"mode":1})).unwrap();
        assert_eq!(app.plot().unwrap().display.nodes.len(), p.display.nodes.len());
    }

    #[test]
    fn finite_volume_cell_reveals_its_internal_faces() {
        let mut app = single(results::tests::solved_fv_channel([8, 4, 1]));
        app.run("results.region", json!({"sets":["Cell"]})).unwrap();
        app.ui.select_workspace(Workspace::Results);
        let p = app.plot().unwrap();
        assert!(p.contour.is_some());
        assert_eq!(p.display.nodes.len(), 8);
        assert_eq!(p.display.tris.len(), 12);
    }
}
