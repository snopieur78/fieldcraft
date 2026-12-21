//! Independent solids bounding a unit cube. Exact one-gray-wall case
//! against black isothermal surroundings (Lienhard & Lienhard §10.4).
mod common;
use common::*;
use fieldcraft_model::*;
use fieldcraft_solver::{Limits, solve_heat};

fn cube(transient: Option<Transient>, eps: f64) -> Grid {
    divided_cube(transient, eps, 1)
}
fn divided_cube(transient: Option<Transient>, eps: f64, n: usize) -> Grid {
    let stride = if n == 1 { 100 } else { 100000 };
    let wall = |i: usize| {
        let mut divisions = [n; 3];
        divisions[i / 2] = 1;
        grid(divisions, ElementKind::Hex8, |mut p| {
            let k = i / 2;
            p[k] = if i.is_multiple_of(2) { (p[k] - 1.) / 8. } else { 1. + p[k] / 8. };
            p
        })
    };
    let mut g = wall(0);
    for i in 1..6 {
        let w = wall(i);
        let offset = i as u32 * stride;
        for (&l, n) in w.model.nodes() {
            g.model.set_node(l + offset, n.xyz).unwrap();
        }
        for (&l, e) in w.model.elements() {
            g.model.set_element(l + offset, e.kind, e.nodes.iter().map(|n| n + offset).collect()).unwrap();
        }
    }
    g.define(iso(1., 0.3), Some(1.), full(), Procedure::HeatTransfer { transient });
    g.model
        .replace_material(
            "Mat",
            Material {
                density: Some(1000.),
                thermal: Some(Thermal { conductivity: Some(Directional::Isotropic(100.)), specific_heat: Some(10.), ..Default::default() }),
                ..Default::default()
            },
        )
        .unwrap();
    let mut surfaces = vec![];
    for i in 0usize..6 {
        let name = format!("wall{i}");
        let faces = wall(i)
            .faces_where(|x| x[i / 2] == (1 - i % 2) as f64)
            .into_iter()
            .map(|f| ElementFace { element: f.element + stride * i as u32, face: f.face })
            .collect();
        g.model.add_set(&name, Set { faces, ..Default::default() }).unwrap();
        surfaces.push(EnclosureSurface { set: name, emissivity: if i == 0 { eps } else { 1. } });
    }
    g.model.add_radiative_enclosure("box", RadiativeEnclosure { surfaces, rays_per_face: 4096 }).unwrap();
    g
}
fn prescribe(g: &mut Grid, i: usize, temp: f64) {
    let name = format!("wall{i}");
    g.bc(&name, BoundaryCondition::Temperature { target: Target::Set(name.clone()), value: temp });
}

#[test]
fn absolute_power_and_reactions_balance_in_both_directions() {
    for (a, b, eps) in [(400., 300., 1.), (400., 300., 0.35), (300., 400., 0.7), (310., 310., 1.)] {
        let mut g = cube(None, eps);
        for i in 0usize..6 {
            prescribe(&mut g, i, if i == 0 { a } else { b })
        }
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        let exact = eps * STEFAN_BOLTZMANN * (a.powi(4) - b.powi(4));
        let hot: f64 = r.nodes.iter().zip(&r.reaction).filter(|(l, _)| **l < 100).map(|(_, q)| q).sum();
        assert!((r.enclosure_flows[0].power - exact).abs() < 1e-8);
        assert!((hot - exact).abs() < 1e-8, "{hot} vs {exact}");
        assert!(r.enclosure_flows.iter().map(|p| p.power).sum::<f64>().abs() < 1e-10);
        assert!(r.reaction_total.abs() < 1e-8 && r.applied_total == 0.);
    }
}

#[test]
fn free_gray_wall_equilibrates_with_black_surroundings() {
    let mut g = cube(None, 0.6);
    for i in 1..6 {
        prescribe(&mut g, i, if i == 1 { 400. } else { 300. })
    }
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    let exact = (0.1998249 * 400_f64.powi(4) + (1. - 0.1998249) * 300_f64.powi(4)).sqrt().sqrt();
    for (&l, &t) in r.nodes.iter().zip(&r.frames[0]) {
        if l < 100 {
            assert!((t - exact).abs() < 1.5, "{t} vs {exact}")
        }
    }
    assert!(r.enclosure_flows[0].power.abs() < 1e-6);
}

#[test]
fn transient_stored_heat_equals_net_input() {
    for theta in [0.5, 1.] {
        let mut g = cube(Some(Transient { initial_temperature: 300., end_time: 4., increment: 1., theta }), 0.8);
        prescribe(&mut g, 0, 400.);
        let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
        let b = r.last_increment.unwrap();
        assert!(b.stored > 0. && (b.stored - r.reaction_total).abs() < 1e-6, "stored {} W vs reaction {} W", b.stored, r.reaction_total);
        assert!(r.frames.last().unwrap().iter().zip(&r.nodes).filter(|(_, l)| **l >= 100).all(|(&x, _)| x > 300. && x < 400.));
        assert!(r.enclosure_flows[0].power > 0.);
    }
}

#[test]
fn open_duplicate_unanchored_and_over_budget_fail() {
    let mut g = cube(None, 0.6);
    assert!(solve_heat(&g.model, None, &Limits::default()).is_err());
    prescribe(&mut g, 0, 400.);
    let small = Limits { max_factor_entries: 100, ..Default::default() };
    assert!(solve_heat(&g.model, None, &small).unwrap_err().to_string().contains("ray budget"));
    let mut c = g.model.radiative_enclosures()["box"].clone();
    c.surfaces.pop();
    g.model.replace_radiative_enclosure("box", c.clone()).unwrap();
    assert!(solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string().contains("open"));
    g.model.add_set("alias", g.model.set("wall0").unwrap().clone()).unwrap();
    c.surfaces.push(EnclosureSurface { set: "alias".into(), emissivity: 0.6 });
    g.model.replace_radiative_enclosure("box", c).unwrap();
    assert!(solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string().contains("already used"));
}
#[test]
fn group_self_view_and_distinct_face_temperatures() {
    let mut g = cube(None, 1.);
    let faces = (1..6).map(|i| g.model.set(&format!("wall{i}")).unwrap().faces[0]).collect();
    g.model.add_set("surroundings", Set { faces, ..Default::default() }).unwrap();
    let mut c = g.model.radiative_enclosures()["box"].clone();
    c.surfaces.truncate(1);
    c.surfaces.push(EnclosureSurface { set: "surroundings".into(), emissivity: 1. });
    g.model.replace_radiative_enclosure("box", c).unwrap();
    for i in 0usize..6 {
        prescribe(&mut g, i, if i == 1 { 400. } else { 300. });
    }
    let v = fieldcraft_solver::heat::enclosure::view_factors(&g.model, "box", None, &Limits::default()).unwrap();
    assert_eq!(v.faces, 6);
    assert_eq!(v.links, 15);
    assert!((v.factors[0][1] - 1.).abs() < 1.1e-12);
    assert!((v.factors[1][0] - 0.2).abs() < 1.1e-12);
    assert!((v.factors[1][1] - 0.8).abs() < 1.1e-12);
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    let expected = STEFAN_BOLTZMANN * (400_f64.powi(4) - 300_f64.powi(4)) * 0.1998249;
    assert!((r.enclosure_flows[1].power - expected).abs() < 0.05 * expected);
    assert!((r.enclosure_flows[0].power + r.enclosure_flows[1].power).abs() < 1e-9);
}

#[test]
fn ambient_radiation_must_not_double_count_a_wall() {
    let mut g = cube(None, 0.8);
    prescribe(&mut g, 0, 350.);
    g.load("space", Load::Radiation { set: "wall1".into(), emissivity: 1., ambient: 270. });
    assert!(solve_heat(&g.model, None, &Limits::default()).unwrap_err().to_string().contains("already used"));
}

#[test]
fn subdivided_wall_factor_and_heat_are_mesh_independent() {
    let mut g = divided_cube(None, 0.8, 4);
    for i in 0usize..6 {
        prescribe(&mut g, i, if i == 0 { 400. } else { 300. });
    }
    let v = fieldcraft_solver::heat::enclosure::view_factors(&g.model, "box", None, &Limits::default()).unwrap();
    eprintln!("{} faces, {} links, F01 = {}, raw = {}", v.faces, v.links, v.factors[0][1], v.raw_error);
    assert_eq!(v.faces, 96);
    assert!((v.factors[0][1] - 0.1998249).abs() < 0.01);
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    assert!((r.enclosure_flows[0].power - 793.85241866).abs() < 1e-7);
}

fn whole(g: &mut Grid, set: &str) {
    g.model
        .replace_radiative_enclosure(
            "box",
            RadiativeEnclosure { surfaces: vec![EnclosureSurface { set: set.into(), emissivity: 1. }], rays_per_face: 4096 },
        )
        .unwrap();
}

#[test]
fn one_solid_group_matches_explicit_cavity_faces() {
    let mut g = divided_cube(None, 1., 2);
    for i in 0..6 {
        prescribe(&mut g, i, if i == 0 { 400. } else { 300. });
    }
    let reference = solve_heat(&g.model, None, &Limits::default()).unwrap();
    let mut faces = Vec::new();
    for i in 0..6 {
        faces.extend_from_slice(&g.model.set(&format!("wall{i}")).unwrap().faces)
    }
    faces.sort();
    let picked = fieldcraft_solver::heat::enclosure::group_faces(&g.model, &["all".into()]).unwrap();
    assert_eq!(picked, [faces.clone()]);
    g.model.add_set("skin", Set { faces, ..Default::default() }).unwrap();
    for name in ["all", "skin"] {
        let check = fieldcraft_solver::heat::enclosure::inspect(&g.model, &[name.into()]).unwrap();
        assert_eq!(check.issue, None);
        assert_eq!(check.normals.len(), 24);
        for f in check.normals {
            let inward = f.direction.iter().zip(f.center).map(|(n, x)| n * (0.5 - x)).sum::<f64>();
            assert!(f.sees_front && (inward - 0.5).abs() < 1e-12);
        }
        whole(&mut g, name);
        let result = solve_heat(&g.model, None, &Limits::default()).unwrap();
        assert_eq!(result.frames, reference.frames);
        let w = &result.enclosure_flows[0];
        assert!((w.area - 6.).abs() < 1e-12 && w.power.abs() < 1e-8);
        let want = STEFAN_BOLTZMANN * (400_f64.powi(4) - 300_f64.powi(4));
        assert!((w.internal_transfer.unwrap() - want).abs() < 1e-8);
        let view = fieldcraft_solver::heat::enclosure::view_factors(&g.model, "box", None, &Limits::default()).unwrap();
        assert_eq!(view.faces, 24);
        assert!((view.factors[0][0] - 1.).abs() < 1.1e-12);
    }
}

#[test]
fn finned_sink_inside_cube_keeps_exposed_faces_and_never_cell_interfaces() {
    // Three cells in the base, one raised fin at each end. Four shared
    // faces remove eight sides, leaving 5*6-8=22 radiating faces.
    let mut g = cube(None, 1.);
    let sink = grid([3, 1, 2], ElementKind::Hex8, |[x, y, z]| [0.125 + 0.75 * x, 0.25 + 0.5 * y, 0.25 + 0.5 * z]);
    let mut fins = vec![];
    for (&id, el) in sink.model.elements() {
        let x = el.nodes.iter().map(|n| sink.param[n][0]).sum::<f64>() / 8.;
        let z = el.nodes.iter().map(|n| sink.param[n][2]).sum::<f64>() / 8.;
        if z > 0.5 && (0.3..0.7).contains(&x) {
            continue;
        }
        for &l in &el.nodes {
            g.model.set_node(l + 1000, sink.model.node(l).unwrap().xyz).unwrap();
        }
        g.model.set_element(id + 1000, el.kind, el.nodes.iter().map(|l| l + 1000).collect()).unwrap();
        fins.push(id + 1000);
    }
    assert_eq!(fins.len(), 5);
    let elements = g.model.elements().keys().copied().collect();
    g.model.replace_set("all", Set { elements, ..Default::default() }).unwrap();
    g.model.add_set("fins", Set { elements: fins, ..Default::default() }).unwrap();
    let mut c = g.model.radiative_enclosures()["box"].clone();
    c.surfaces.push(EnclosureSurface { set: "fins".into(), emissivity: 0.6 });
    g.model.replace_radiative_enclosure("box", c).unwrap();
    for i in 0..6 {
        prescribe(&mut g, i, 300.);
    }
    let view = fieldcraft_solver::heat::enclosure::view_factors(&g.model, "box", None, &Limits::default()).unwrap();
    let groups: Vec<_> = g.model.radiative_enclosures()["box"].surfaces.iter().map(|s| s.set.clone()).collect();
    let check = fieldcraft_solver::heat::enclosure::inspect(&g.model, &groups).unwrap();
    assert_eq!(check.issue, None);
    assert_eq!(check.normals.len(), 28);
    let faces = check.normals.iter().map(|f| f.face).collect();
    g.model.add_set("cavity", Set { faces, ..Default::default() }).unwrap();
    assert_eq!(fieldcraft_solver::heat::enclosure::inspect(&g.model, &["cavity".into()]).unwrap().issue, None);
    assert_eq!(view.faces, 28);
    assert!(view.factors[6][6] > 0.);
    assert!((view.factors[6].iter().sum::<f64>() - 1.).abs() < 1.1e-12);
    whole(&mut g, "all");
    let r = solve_heat(&g.model, None, &Limits::default()).unwrap();
    assert!(r.frames[0].iter().all(|t| (*t - 300.).abs() < 1e-8));
    assert!(r.enclosure_flows[0].internal_transfer.unwrap() < 1e-8);
    let view = fieldcraft_solver::heat::enclosure::view_factors(&g.model, "box", None, &Limits::default()).unwrap();
    assert_eq!(view.faces, 28);
}

#[test]
fn open_element_group_cannot_be_a_closed_enclosure() {
    let mut g = cube(None, 1.);
    g.model.add_set("open", Set { elements: g.model.elements().keys().take(5).copied().collect(), ..Default::default() }).unwrap();
    whole(&mut g, "open");
    prescribe(&mut g, 0, 350.);
    assert!(solve_heat(&g.model, None, &Limits::default()).is_err());
}

#[test]
fn normals_detect_open_skin_and_closed_outward_skin_before_solving() {
    use fieldcraft_solver::heat::enclosure::inspect;
    let mut g = cube(None, 1.);
    let open = inspect(&g.model, &["wall0".into()]).unwrap();
    assert!(open.issue.is_some());
    assert_eq!(open.normals.len(), 1);
    let id = open.normals[0].face.element;
    g.model.add_set("mixed", Set { elements: vec![id], faces: vec![open.normals[0].face], ..Default::default() }).unwrap();
    let mixed = inspect(&g.model, &["mixed".into()]).unwrap();
    assert_eq!(mixed.normals.len(), 1);
    assert_eq!(mixed.normals[0].face, open.normals[0].face);
    let faces = g.model.exterior_faces().into_iter().filter(|f| f.element == id).collect();
    g.model.add_set("outward", Set { faces, ..Default::default() }).unwrap();
    let wrong = inspect(&g.model, &["outward".into()]).unwrap();
    assert_eq!(wrong.normals.len(), 6);
    assert!(wrong.normals.iter().all(|n| !n.sees_front));
    assert!(wrong.issue.unwrap().contains("outside"));
}
