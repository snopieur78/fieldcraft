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
    g.model
        .add_thermal_coupling(
            "gap",
            ThermalCoupling { surface_a: "A".into(), surface_b: "B".into(), conductance: Some(4.), max_gap: 0.01, ..Default::default() },
        )
        .unwrap();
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
fn rejects_partial_overlap_and_duplicate_pair() {
    for reason in ["coverage", "already belongs"] {
        let mut g = slabs(ElementKind::Hex8, 2, if reason == "coverage" { 0.1 } else { 0. }, None);
        hold(&mut g, 0., 300., "left");
        let c = g.model.thermal_coupling("gap").unwrap().clone();
        if reason == "already belongs" {
            g.model.add_thermal_coupling("duplicate", c).unwrap();
        }
        let e = solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string();
        assert!(e.contains(reason), "{e}");
    }
}

// Bergman et al., Fundamentals of Heat and Mass Transfer, 7th ed., ch. 13.
// The reference uses fourth powers directly, independently of the solver's
// factored secant coefficient and symmetric iteration matrix.
fn radiated(a: f64, b: f64) -> f64 {
    STEFAN_BOLTZMANN * (a.powi(4) - b.powi(4)) / (1. / 0.8 + 1. / 0.6 - 1.)
}

fn layer(g: &mut Grid, table: bool, radiation: bool) {
    let mut c = g.model.thermal_coupling("gap").unwrap().clone();
    c.conductance = None;
    if table {
        g.model.add_conductivity_table("Gas", TemperatureTable(vec![[300., 0.02], [500., 0.06]])).unwrap();
        c.conductivity_table = Some("Gas".into());
        c.thickness = Some(0.01);
        g.model.replace_thermal_coupling("gap", c.clone()).unwrap();
    } else {
        g.model.remove_thermal_coupling("gap").unwrap();
    }
    if radiation {
        g.model
            .add_thermal_coupling(
                "Radiation",
                ThermalCoupling {
                    surface_a: c.surface_a,
                    surface_b: c.surface_b,
                    max_gap: c.max_gap,
                    emissivity_a: Some(0.8),
                    emissivity_b: Some(0.6),
                    ..Default::default()
                },
            )
            .unwrap();
    }
}

#[test]
fn parallel_objects_share_one_overlap_without_a_search_limit() {
    let mut g = slabs(ElementKind::Hex8, 3, 0., None);
    hold(&mut g, 1., 425., "left");
    hold(&mut g, 2., 375., "right");
    let mut r = ThermalCoupling {
        surface_a: "B".into(),
        surface_b: "A".into(),
        max_gap: 0.01,
        emissivity_a: Some(0.6),
        emissivity_b: Some(0.8),
        ..Default::default()
    };
    g.model.add_thermal_coupling("Radiation", r.clone()).unwrap();
    let out = solve_heat(&g.model, None, &Limits::default()).unwrap();
    assert_eq!(out.transfers.len(), 1);
    let f = &out.transfers[0];
    assert_eq!(f.name, "gap");
    assert_eq!(f.radiative_coupling.as_deref(), Some("Radiation"));
    assert!((f.power - 200. - radiated(425., 375.)).abs() < 1e-8);
    r.max_gap = 0.;
    g.model.replace_thermal_coupling("Radiation", r).unwrap();
    let again = solve_heat(&g.model, None, &Limits::default()).unwrap();
    assert_eq!(again.transfers[0].power, f.power);
    g.model.remove_thermal_coupling("Radiation").unwrap();
    assert!((solve_heat(&g.model, None, &Limits::default()).unwrap().transfers[0].power - 200.).abs() < 1e-8);
}

#[test]
fn gap_laws_conserve_power_in_both_directions_and_at_equal_temperature() {
    for (table, radiation) in [(true, false), (false, true), (true, true)] {
        for (a, b) in [(500., 300.), (300., 500.), (400., 400.), (650., 550.)] {
            let mut g = slabs(ElementKind::Tet4, 2, 0., None);
            layer(&mut g, table, radiation);
            hold(&mut g, 1., a, "left");
            hold(&mut g, 2., b, "right");
            let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
            let hc = if !table {
                0.
            } else if a + b > 1000. {
                6.
            } else {
                4.
            };
            let qr = if radiation { radiated(a, b) } else { 0. };
            let expected = hc * (a - b) + qr;
            let flow = &r.transfers[0];
            let terms = flow.components.unwrap();
            assert!((flow.power - expected).abs() < 1e-8, "{flow:?}");
            assert!((terms.h_cond - hc).abs() < 1e-10);
            assert!((terms.radiation - qr).abs() < 1e-8 && (terms.conduction - hc * (a - b)).abs() < 1e-8);
            if radiation && a == b {
                assert!((terms.h_rad - 4. * STEFAN_BOLTZMANN * a.powi(3) / (1. / 0.8 + 1. / 0.6 - 1.)).abs() < 1e-9);
            }
            let left: f64 = r.nodes.iter().zip(&r.reaction).filter(|(l, _)| **l < 100).map(|(_, q)| q).sum();
            assert!((left - expected).abs() < 1e-8 && r.reaction_total.abs() < 1e-8);
        }
    }
}

#[test]
fn conductivity_over_thickness_is_independent_of_geometric_gap() {
    let mut g = slabs(ElementKind::Hex8, 3, 0., None);
    hold(&mut g, 0., 500., "hot");
    hold(&mut g, 3., 300., "cold");
    let linear = solve_heat(&g.model, None, &Limits::default()).unwrap();
    let mut c = g.model.thermal_coupling("gap").unwrap().clone();
    c.conductance = None;
    c.max_gap = 0.05;
    c.thickness = Some(0.01);
    c.conductivity = Some(0.04);
    g.model.replace_thermal_coupling("gap", c).unwrap();
    let layer = solve_heat(&g.model, None, &Limits::default()).unwrap();
    assert_eq!(layer.temperature(), linear.temperature());
}

#[test]
fn automatic_thickness_follows_the_mesh_but_manual_thickness_does_not() {
    let mut g = slabs(ElementKind::Hex8, 3, 0., None);
    hold(&mut g, 1., 400., "left");
    hold(&mut g, 2., 300., "right");
    g.model.add_conductivity_table("Gas", TemperatureTable(vec![[300., 0.02], [400., 0.032]])).unwrap();
    let mut c = g.model.thermal_coupling("gap").unwrap().clone();
    c.max_gap = 0.;
    c.conductance = None;
    c.conductivity = Some(0.026);
    c.from_geometry = true;
    g.model.replace_thermal_coupling("gap", c.clone()).unwrap();
    let original = g.model.nodes().clone();
    for gap in [0.002, 0.02, 0.] {
        for (&l, n) in original.range(100..) {
            let [x, y, z] = n.xyz;
            g.model.set_node(l, [0.1 + gap + (x - 0.11), y, z]).unwrap();
        }
        let measured = fieldcraft_solver::heat::geometric_gap(&g.model, "A", "B").unwrap();
        assert!((measured - gap).abs() < 1e-14);
        for table in [false, true] {
            let k = ThermalCoupling { conductivity: (!table).then_some(0.026), conductivity_table: table.then(|| "Gas".into()), ..c.clone() };
            g.model.replace_thermal_coupling("gap", k.clone()).unwrap();
            let auto = solve_heat(&g.model, None, &Limits::default());
            if gap == 0. {
                assert!(auto.unwrap_err().to_string().contains("zero geometric gap"));
            } else {
                assert!((auto.unwrap().transfers[0].power - 100. * 0.026 / gap).abs() < 1e-8);
            }
            g.model.replace_thermal_coupling("gap", ThermalCoupling { from_geometry: false, thickness: Some(0.02), ..k }).unwrap();
            let manual = solve_heat(&g.model, None, &Limits::default()).unwrap();
            assert!((manual.transfers[0].power - 130.).abs() < 1e-8);
        }
    }
}

#[test]
fn nonlinear_free_traces_reproduce_the_series_solution_and_refuse_early_exit() {
    // Impose exterior temperatures giving known free interface temperatures.
    for (table, radiation) in [(true, false), (false, true), (true, true)] {
        let mut g = slabs(ElementKind::Hex8, 3, 0., None);
        layer(&mut g, table, radiation);
        let (a, b) = (425., 375.);
        let q = if table { 4. * (a - b) } else { 0. } + if radiation { radiated(a, b) } else { 0. };
        hold(&mut g, 0., a + 0.1 * q, "hot");
        hold(&mut g, 3., b - 0.1 * q, "cold");
        let err = solve_heat(&g.model, None, &Limits { max_newton_iterations: 1, ..Default::default() }).unwrap_err();
        assert!(matches!(err, fieldcraft_solver::Error::NotConverged(_)), "{err}");
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        assert!((r.transfers[0].power - q).abs() < 1e-6, "{:?}", r.transfers);
        for (label, t) in r.nodes.iter().zip(r.temperature()) {
            match g.param[label][0] {
                1. => assert!((t - a).abs() < 1e-7),
                2. => assert!((t - b).abs() < 1e-7),
                _ => {}
            }
        }
        assert!(r.reaction_total.abs() < 1e-7);
    }
}

#[test]
fn internal_radiation_with_a_power_input_transmits_heat_without_an_ambient_sink() {
    let mut g = slabs(ElementKind::Hex8, 2, 0., None);
    layer(&mut g, false, true);
    g.face_set("inlet", |p| p[0] == 0.);
    g.load("power", Load::SurfaceFlux { set: "inlet".into(), flux: 100. });
    hold(&mut g, 3., 300., "cold");
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    assert!((r.transfers[0].power - 100.).abs() < 1e-6);
    assert!((r.reaction_total + 100.).abs() < 1e-6);
}

#[test]
fn nonlinear_transient_weights_both_gap_endpoints_and_conserves_each_slab() {
    for theta in [0.5, 1.] {
        let dt = 0.1;
        let mut g = slabs(ElementKind::Hex8, 2, 0., Some(Transient { initial_temperature: 300., end_time: 0.4, increment: dt, theta }));
        layer(&mut g, true, true);
        g.face_set("inlet", |p| p[0] == 0.);
        g.load("power", Load::SurfaceFlux { set: "inlet".into(), flux: 10. });
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        let mut old_q = 0.;
        let mut old_energy = 0.;
        for frame in r.frames.iter().skip(1) {
            let surface = |x: f64| {
                let set = g.nodes_where(|p| p[0] == x);
                set.iter().map(|l| frame[r.nodes.binary_search(l).unwrap()]).sum::<f64>() / set.len() as f64
            };
            let (a, b) = (surface(1.), surface(2.));
            let h = 2. + 0.02 * ((a + b) / 2. - 300.).clamp(0., 200.);
            let q = h * (a - b) + radiated(a, b);
            let energy = 0.05 * (b + surface(3.) - 600.);
            assert!(((energy - old_energy) / dt - theta * q - (1. - theta) * old_q).abs() < 1e-6);
            (old_q, old_energy) = (q, energy);
        }
        assert!((r.last_increment.unwrap().stored - 10.).abs() < 1e-6);
        assert!((r.transfers[0].power - old_q).abs() < 1e-6);
    }
}
