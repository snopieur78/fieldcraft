//! A temporary mask on the current model mesh. Never map model labels onto
//! imported grids, sampled surfaces or a solver's independent lattice.
use crate::{
    CommandKind, CommandSpec, EngineError, Result, Session,
    requirement::Requirement,
    schema::{Collection, choice, references},
};
use fieldcraft_render::{Aabb3, DisplayMesh};
use serde_json::{Value, json};
use std::{collections::BTreeSet, sync::Arc};

pub const REGION: CommandSpec = CommandSpec {
    id: "results.region",
    label: "Result Region",
    params: r#"{"sets":["Barre-A","Barre-B"],"range":"visible"|"global"} — isolate the union of element groups on native mesh results. Empty sets restore the entire model. Range defaults to visible."#,
    form: Some(&[
        references("sets", "Groups", Collection::Set).help("Show elements of these groups. Leave empty to show the entire model."),
        choice("range", "Range", &[("visible", "Visible"), ("global", "Global")])
            .def("\"visible\"")
            .help("Use visible nodes or the full result for automatic legend limits."),
    ]),
    kind: CommandKind::Session,
    requires: &[Requirement::Result],
    run: change,
};

#[derive(Debug)]
pub struct Region {
    pub sets: Vec<String>,
    pub local: bool,
    revision: u64,
    opened: u64,
    elements: BTreeSet<u32>,
}

impl Session {
    /// Only results indexed by current model nodes can use an element mask.
    pub fn supports_result_region(&self) -> bool {
        crate::external_view::visible(self).is_none()
            && self.results_view.as_ref().and_then(|v| self.result(&v.step)).is_some_and(|r| r.grid().is_none() && !r.nodes().is_empty())
    }

    pub fn result_region(&self) -> Option<&Arc<Region>> {
        self.result_region.as_ref().filter(|r| r.opened == self.opened() && r.revision == self.revision() && self.supports_result_region())
    }

    /// Keep ordinary body visibility independent of the Results mask.
    pub fn result_hidden_elements(&self) -> BTreeSet<u32> {
        let mut hidden = self.hidden_elements();
        if let Some(region) = self.result_region() {
            hidden.extend(self.model.elements().keys().filter(|id| !region.elements.contains(id)).copied());
        }
        hidden
    }

    /// Rebuild the skin so internal faces become visible. Drop loose nodes too.
    pub fn region_display(&self) -> Option<DisplayMesh> {
        self.region_display_with_hidden().map(|(mesh, _)| mesh)
    }

    /// Build the skin and its visibility mask together so shared edges have only visible owners.
    pub fn region_display_with_hidden(&self) -> Option<(DisplayMesh, BTreeSet<u32>)> {
        let region = self.result_region()?;
        let hidden = self.result_hidden_elements();
        let mut d = DisplayMesh::from_model_hiding(&self.model, &hidden);
        let nodes: BTreeSet<u32> =
            region.elements.difference(&hidden).filter_map(|id| self.model.element(*id)).flat_map(|e| e.nodes.iter().copied()).collect();
        d.bounds = Aabb3::EMPTY;
        d.nodes.retain(|n| nodes.contains(&n.label));
        for n in &d.nodes {
            d.bounds.add(n.p);
        }
        Some((d, hidden))
    }
}

fn change(s: &mut Session, p: &Value) -> Result<Value> {
    let mut sets: Vec<String> = super::opt(p, "sets")?.unwrap_or_default();
    let local = match super::opt::<&str>(p, "range")? {
        Some("visible") | None => true,
        Some("global") => false,
        _ => return Err(EngineError::Params("range must be visible or global".into())),
    };
    if sets.is_empty() {
        s.result_region = None;
        return Ok(json!({"sets":[],"range":"global"}));
    }
    if !s.supports_result_region() {
        return Err(EngineError::Params("Choose a current result on the model mesh before isolating groups.".into()));
    }
    sets.sort_unstable();
    sets.dedup();
    let mut elements = BTreeSet::new();
    for name in &sets {
        if let Some(why) = s.model.set(name).and_then(|set| set.stale.as_deref()) {
            return Err(EngineError::Params(format!("Group '{name}' is stale: {why}. Define it again before filtering results.")));
        }
        let group = s.model.resolve_set(name)?;
        if group.elements.is_empty() {
            return Err(EngineError::Params(format!("Group '{}' has no elements. Choose an element or body group.", fieldcraft_model::short(name))));
        }
        elements.extend(group.elements);
    }
    let hidden = s.hidden_elements();
    if elements.is_subset(&hidden) {
        return Err(EngineError::Params("All elements in these groups are hidden. Show their bodies first.".into()));
    }
    let nodes = s.results_view.as_ref().and_then(|v| s.result(&v.step)).map(|r| r.nodes()).unwrap_or_default();
    if !elements
        .difference(&hidden)
        .filter_map(|id| s.model.element(*id))
        .any(|element| element.nodes.iter().any(|label| nodes.binary_search(label).is_ok()))
    {
        return Err(EngineError::Params("The selected elements have no nodes in this result.".into()));
    }
    let reply = json!({"sets":sets,"range":if local {"visible"} else {"global"},"elements":elements.len()});
    s.result_region = Some(Arc::new(Region { sets, local, revision: s.revision(), opened: s.opened(), elements }));
    Ok(reply)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn remeshed_labels_cannot_silently_select_other_results() {
        let mut s = Session::default();
        let recipe: Value = serde_json::from_str(include_str!("../../../../examples/thermal-bars/recipe.json")).unwrap();
        s.run_script(&recipe).unwrap();
        s.model.add_set("Old", fieldcraft_model::Set { elements: vec![1], ..Default::default() }).unwrap();
        s.model.mark_sets_stale(&["Old".into()], "remeshed");
        s.execute("results.contour", &json!({"step":"Thermique","field":"temperature"})).unwrap();
        s.execute("results.region", &json!({"sets":["Barre-A"]})).unwrap();
        let error = s.execute("results.region", &json!({"sets":["Old"]})).unwrap_err();
        assert!(error.to_string().contains("stale"), "{error}");
        assert_eq!(s.result_region().unwrap().sets, ["Barre-A"]);
    }

    #[test]
    fn union_is_temporary_atomic_and_respects_the_mesh() {
        let mut s = Session::default();
        let recipe: Value = serde_json::from_str(include_str!("../../../../examples/thermal-bars/recipe.json")).unwrap();
        s.run_script(&recipe).unwrap();
        let rev = s.revision();
        s.execute("results.contour", &json!({"step":"Thermique","field":"temperature"})).unwrap();
        let r = s.execute("results.region", &json!({"sets":["Barre-A","Barre-A"]})).unwrap();
        assert_eq!(r["elements"], 40);
        let d = s.region_display().unwrap();
        assert_eq!(d.nodes.len(), 99);
        assert!(d.tris.iter().all(|t| t.element <= 40));
        for bad in [json!({"sets":["Chaud"]}), json!({"sets":["Barre-B","missing"]}), json!({"sets":["Interface-B"]}), json!({"range":"bad"})] {
            assert!(s.execute("results.region", &bad).is_err());
            assert_eq!(s.result_region().unwrap().sets, ["Barre-A"]);
        }
        let all = s.execute("results.region", &json!({"sets":["Barre-B","Barre-A"],"range":"global"})).unwrap();
        assert_eq!(all["elements"], 200);
        assert!(!s.result_region().unwrap().local);
        s.execute("results.region", &json!({"sets":[]})).unwrap();
        assert!(s.region_display().is_none());
        assert_eq!(rev, s.revision());
        assert!(s.hidden_elements().is_empty());

        s.execute("results.region", &json!({"sets":["Barre-A"]})).unwrap();
        s.execute("results.clear", &json!({})).unwrap();
        assert!(s.result_region.is_none());
        s.execute("results.contour", &json!({"step":"Thermique","field":"temperature"})).unwrap();
        s.execute("results.region", &json!({"sets":["Barre-A"]})).unwrap();
        s.execute("mesh.node.add", &json!({"label":400,"xyz":[0,0,1]})).unwrap();
        assert!(s.result_region().is_none());
        assert!(!s.supports_result_region());
    }
}
