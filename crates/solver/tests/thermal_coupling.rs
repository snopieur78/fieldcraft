//! Two slabs in series with a massless interface. Fourier's law gives
//! P = A ΔT / (L_a/k_a + 1/h + L_b/k_b) (Carslaw & Jaeger, ch. I).
mod common;
use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, solve_heat};

fn slabs(kind: ElementKind, divisions: usize, shift: f64, transient: Option<Transient>) -> Grid {
    let mut g = grid([1, 1, 1], ElementKind::Hex8, |[x, y, z]| [0.1 * x, y, z]);
    let right = grid([1, divisions, 1], kind, |[x, y, z]| [0.11 + 0.1 * x, y + shift, z]);
    for (&l, n) in right.model.nodes() {
        g.model.set_node(l + 100, n.xyz).unwrap();
        let [x, y, z] = right.param[&l];
        g.param.insert(l + 100, [x + 2.0, y, z]);
    }
    for (&l, e) in right.model.elements() {
        g.model.set_element(l + 1, e.kind, e.nodes.iter().map(|n| n + 100).collect()).unwrap();
    }
    g.define(iso(1., 0.3), Some(1.), full(), Procedure::HeatTransfer { transient });
    g.model
        .replace_material(
            "Mat",
            Material {
                density: Some(1.),
                thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(1.)), specific_heat: Some(1.), ..Default::default() }),
                ..Default::default()
            },
        )
        .unwrap();
    for (name, x) in [("A", 1.), ("B", 2.)] {
        g.face_set(name, |p| p[0] == x);
    }
    g.model.add_thermal_coupling("gap", ThermalCoupling { surface_a: "A".into(), surface_b: "B".into(), conductance: 4., max_gap: 0.01 }).unwrap();
    g
}

fn hold(g: &mut Grid, x: f64, value: f64, name: &str) {
    g.node_set(name, |p| p[0] == x);
    g.bc(name, BoundaryCondition::Temperature { target: Target::Set(name.into()), value });
}

#[test]
fn prescribed_traces_are_conservative_and_signed() {
    for (a, b) in [(573.15, 323.15), (323.15, 573.15), (300., 300.)] {
        let mut g = slabs(ElementKind::Hex8, 2, 0., None);
        hold(&mut g, 1., a, "left");
        hold(&mut g, 2., b, "right");
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        let want = 4. * (a - b);
        let flow = &r.transfers[0];
        assert!((flow.area - 1.).abs() < 1e-12 && (flow.power - want).abs() < 1e-8, "{flow:?}");
        let left: f64 = r.nodes.iter().zip(&r.reaction).filter(|(l, _)| **l < 100).map(|(_, q)| q).sum();
        assert!((left - want).abs() < 1e-8 && r.reaction_total.abs() < 1e-8);
        assert!(r.loads.is_empty() && r.applied_total.abs() < 1e-8);
    }
}

#[test]
fn slab_resistances_add_for_nonmatching_meshes_in_either_order() {
    for (kind, n) in [(ElementKind::Hex8, 1), (ElementKind::Hex8, 3), (ElementKind::Tet4, 2)] {
        let mut g = slabs(kind, n, 0., None);
        hold(&mut g, 0., 573.15, "hot");
        hold(&mut g, 3., 323.15, "cold");
        let want = 250. / (0.1 + 0.25 + 0.1);
        for sign in [1., -1.] {
            let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
            assert!((r.transfers[0].power - sign * want).abs() < 1e-8, "{:?}", r.transfers);
            for (l, t) in r.nodes.iter().zip(r.temperature()) {
                let x = g.param[l][0];
                let expected = if x <= 1. { 573.15 - x * 0.1 * want } else { 323.15 + (3. - x) * 0.1 * want };
                assert!((t - expected).abs() < 1e-8, "node {l}: {t} vs {expected}");
            }
            let mut c = g.model.thermal_coupling("gap").unwrap().clone();
            std::mem::swap(&mut c.surface_a, &mut c.surface_b);
            g.model.replace_thermal_coupling("gap", c).unwrap();
        }
    }
}

#[test]
fn internal_power_is_not_an_external_source_in_transient_heat() {
    let mut g = slabs(ElementKind::Hex8, 2, 0., Some(Transient { initial_temperature: 300., end_time: 1., increment: 0.25, theta: 0.5 }));
    g.face_set("inlet", |p| p[0] == 0.);
    g.load("in", Load::SurfaceFlux { set: "inlet".into(), flux: 2. });
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    let b = r.last_increment.unwrap();
    assert!(r.transfers[0].power > 0.);
    assert!((b.stored - 2.).abs() < 1e-8 && (b.supplied - 2.).abs() < 1e-8 && r.reaction_total.abs() < 1e-8);
    // At each increment the two equal volumes gain precisely the input
    // energy. Integrate the linear temperature through each slab separately.
    for (time, frame) in r.times.iter().zip(&r.frames) {
        let rise = |x: f64| {
            let nodes = g.nodes_where(|p| p[0] == x);
            nodes.iter().map(|n| frame[r.nodes.binary_search(n).unwrap()] - 300.).sum::<f64>() / nodes.len() as f64
        };
        let energy = 0.05 * (rise(0.) + rise(1.) + rise(2.) + rise(3.));
        assert!((energy - 2. * time).abs() < 1e-9, "{time}: {energy}");
    }
}

#[test]
fn finite_conductance_transmits_an_anchor_but_does_not_create_one() {
    let mut g = slabs(ElementKind::Hex8, 2, 0., None);
    let err = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("undetermined"), "{err}");
    hold(&mut g, 0., 300., "left");
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    assert!(r.temperature().iter().all(|t| (t - 300.).abs() < 1e-9));
    assert!(r.transfers[0].power.abs() < 1e-9);
    g.model.add_tie("weld", Tie::new("A", "B")).unwrap();
    let err = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("already belongs to a tie"), "{err}");
}

#[test]
fn rejects_cooriented_faces_and_honours_the_work_limit() {
    let mut g = slabs(ElementKind::Hex8, 2, 0., None);
    hold(&mut g, 0., 300., "left");
    let limits = Limits { max_factor_entries: 1, ..Limits::default() };
    assert!(matches!(solve_heat(&g.model, None, &limits), Err(fieldcraft_solver::Error::Limit(_))));
    g.face_set("outside", |p| p[0] == 3.);
    let mut c = g.model.thermal_coupling("gap").unwrap().clone();
    c.max_gap = 1.;
    c.surface_b = "outside".into();
    g.model.replace_thermal_coupling("gap", c).unwrap();
    let err = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
    assert!(err.contains("face each other"), "{err}");
}

#[test]
fn rejects_partial_overlap_excess_gap_and_duplicate_pair() {
    for reason in ["coverage", "maximum gap", "already belongs"] {
        let mut g = slabs(ElementKind::Hex8, 2, if reason == "coverage" { 0.1 } else { 0. }, None);
        hold(&mut g, 0., 300., "left");
        let mut c = g.model.thermal_coupling("gap").unwrap().clone();
        if reason == "maximum gap" {
            c.max_gap = 0.;
            g.model.replace_thermal_coupling("gap", c).unwrap();
        } else if reason == "already belongs" {
            g.model.add_thermal_coupling("duplicate", c).unwrap();
        }
        let e = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
        assert!(e.contains(reason), "{e}");
    }
}
