use super::*;

// Analytic rectangular cavities. Each polygon's solid lies behind it.
fn cavity(size: [f64; 3]) -> Vec<Polygon> {
    (0usize..6)
        .map(|i| {
            let k = i / 2;
            let mut p = vec![];
            for (u, v) in [(0., 0.), (1., 0.), (1., 1.), (0., 1.)] {
                let mut a = [0.; 3];
                a[k] = (i % 2) as f64 * size[k];
                a[(k + 1) % 3] = u * size[(k + 1) % 3];
                a[(k + 2) % 3] = v * size[(k + 2) % 3];
                p.push(a);
            }
            let mut center = [0.; 3];
            center[k] = if i.is_multiple_of(2) { -size[k] } else { 2. * size[k] };
            Polygon::new(p, center).unwrap()
        })
        .collect()
}
fn factors(p: &[Polygon], rays: usize) -> Vec<Vec<f64>> {
    let (links, raw) = trace(p, rays, &mut Budget::new(&Limits::default())).unwrap();
    let mut f = vec![vec![0.; p.len()]; p.len()];
    for e in links {
        assert!(e.w > 0.);
        f[e.a][e.b] = e.w / p[e.a].area;
        f[e.b][e.a] = e.w / p[e.b].area;
    }
    for (i, row) in f.iter().enumerate() {
        assert_eq!(row[i], 0.);
        assert!((row.iter().sum::<f64>() - 1.).abs() < 1.1e-12);
        for (j, &x) in row.iter().enumerate() {
            assert!((p[i].area * x - p[j].area * f[j][i]).abs() < 1e-12 * p[i].area);
        }
    }
    eprintln!("rays={rays}  F01={}  raw={raw}", f[0][1]);
    f
}

#[test]
fn cube_reference_and_determinism() {
    // Sönmez et al., 2019, Fig. 7, opposite faces of a unit cube.
    let p = cavity([1.; 3]);
    let f = fieldcraft_parallel::with_threads(1, || factors(&p, 4096));
    let g = fieldcraft_parallel::with_threads(4, || factors(&p, 4096));
    assert_eq!(f, g);
    let opposite = 0.1998249;
    for (rays, tol) in [(4096, 0.01), (65536, 0.002)] {
        let f = factors(&p, rays);
        for (i, row) in f.iter().enumerate() {
            for (j, &x) in row.iter().enumerate().filter(|(j, _)| *j != i) {
                let target = if i / 2 == j / 2 { opposite } else { (1. - opposite) / 4. };
                assert!((x - target).abs() < tol, "{i} {j} {x}");
            }
        }
    }
}

#[test]
fn rectangular_box_reciprocity_scaling_and_triangle_split() {
    let f = factors(&cavity([1., 2., 3.]), 4096);
    let g = factors(&cavity([0.125, 0.25, 0.375]), 4096);
    assert_eq!(f, g);
    let mut p = cavity([1.; 3]);
    p.pop();
    for (a, b) in [([1., 0., 1.], [1., 1., 1.]), ([1., 1., 1.], [0., 1., 1.])] {
        p.push(Polygon::new(vec![[0., 0., 1.], a, b], [0., 0., 2.]).unwrap());
    }
    let h = factors(&p, 16384);
    assert!((h[4][5] + h[4][6] - 0.1998249).abs() < 0.005);
    assert_eq!(h[5][6], 0.);
}

#[test]
fn missing_duplicated_flipped_and_warped_faces_refused() {
    let mut p = cavity([1.; 3]);
    assert!(closed(&p[..5]).is_err());
    p.push(p[0].clone());
    assert!(closed(&p).is_err());
    p.pop();
    p[0] = Polygon::new(vec![[0., 0., 0.], [0., 0., 1.], [0., 1., 1.], [0., 1., 0.]], [0.5; 3]).unwrap();
    assert!(closed(&p).is_err());
    assert!(Polygon::new(vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.1]], [0., 0., 1.]).is_err());
}

#[test]
fn opaque_intermediate_wall_blocks_all_direct_exchange() {
    let mut boxes = cavity([1.; 3]);
    // Put a second closed cell farther down the same axis.
    for i in 0usize..6 {
        let k = i / 2;
        let mut p = vec![];
        for (u, v) in [(0., 0.), (1., 0.), (1., 1.), (0., 1.)] {
            let mut a = [0.; 3];
            a[k] = (i % 2) as f64;
            a[(k + 1) % 3] = u;
            a[(k + 2) % 3] = v;
            a[0] += 2.;
            p.push(a)
        }
        let mut c = [0.; 3];
        c[k] = if i.is_multiple_of(2) { -1. } else { 2. };
        c[0] += 2.;
        boxes.push(Polygon::new(p, c).unwrap());
    }
    let f = factors(&boxes, 1024);
    assert!(f[..6].iter().all(|row| row[6..].iter().all(|&x| x == 0.)));
}

#[test]
fn parallel_plate_resistance_multiple_reflections_and_sign() {
    for eps in [[1., 1.], [0.8, 0.35], [0.01, 0.02], [1., 0.7]] {
        let b = BoxExchange {
            name: "plates".into(),
            groups: vec![],
            openings: vec![],
            raw_error: 0.,
            patches: eps.into_iter().enumerate().map(|(i, eps)| Patch { nodes: vec![(i, 2.)], area: 2., eps, group: i }).collect(),
            links: vec![Link { a: 0, b: 1, w: 2. }],
        };
        for t in [[400., 300.], [300., 400.], [320., 320.], [0., 300.]] {
            let (_, q) = b.powers(&t, 0.).unwrap();
            let exact = 2. * STEFAN_BOLTZMANN * (t[0].powi(4) - t[1].powi(4)) / (1. / eps[0] + 1. / eps[1] - 1.);
            assert!((q[0] - exact).abs() < 1e-9);
            assert_eq!(q[0], -q[1]);
        }
        assert!(b.powers(&[-1., 300.], 0.).is_err());
    }
}
#[test]
fn inner_convex_cube_intercepts_rays_and_sees_only_outer_shell() {
    // Two nested cubes. F_inner,outer = 1 exactly by convexity and
    // F_outer,inner = A_inner/A_outer = 1/4 by reciprocity.
    let mut p = cavity([2.; 3]);
    for i in 0usize..6 {
        let k = i / 2;
        let mut points = vec![];
        for (u, v) in [(0., 0.), (1., 0.), (1., 1.), (0., 1.)] {
            let mut a = [0.5; 3];
            a[k] += (i % 2) as f64;
            a[(k + 1) % 3] += u;
            a[(k + 2) % 3] += v;
            points.push(a);
        }
        p.push(Polygon::new(points, [1.; 3]).unwrap());
    }
    let f = factors(&p, 4096);
    for row in &f[6..] {
        assert!(row[6..].iter().all(|&x| x == 0.));
        assert!((row[..6].iter().sum::<f64>() - 1.).abs() < 1.1e-12);
    }
    let outer_to_inner = f[..6].iter().map(|row| row[6..].iter().sum::<f64>()).sum::<f64>() / 6.;
    assert!((outer_to_inner - 0.25).abs() < 1e-12);
    assert!(f[0][1] < 0.1);
}
