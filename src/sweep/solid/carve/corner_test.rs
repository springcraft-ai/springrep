#[test]
fn a_crossing_uses_the_shared_corner_on_both_sheets() {
    let body =
        crate::primitive::block(&crate::math::Frame::WORLD, Vec3::new(1., 1., 1.), "box").unwrap();
    let motion = Motion::Slide(Vec3::new(1., 1., 1.));
    let carve = Carve::new(&body, &motion).unwrap();
    let sheets = moving::all_sheets(&body, &motion).unwrap().unwrap();
    let net = Net::new(&Run::NONE, &carve, &body, sheets, carve.size / 32.).unwrap();
    let vertex = Vec3::Z * 0.5;
    let caps: Vec<_> = net
        .sheets
        .iter()
        .enumerate()
        .filter_map(|(i, sh)| {
            let SheetMap::Cap {
                tau: 0., surface, ..
            } = &sh.map
            else {
                return None;
            };
            let q = surface.project(vertex);
            (sh.point(q)?.dist(vertex) <= FIT).then_some(i)
        })
        .collect();
    let [a, b] = caps[..] else {
        panic!("two incident planes expected")
    };
    for (a, b) in [(a, b), (b, a)] {
        let sys = Sys::Cross(a, b);
        let step = Vec3::Z * (tol::LINEAR / 2.);
        let q = [a, b].map(|s| net.inverse(s, 0., vertex + step, None).unwrap());
        let trace = net.node(sys, q).unwrap();
        assert!(trace.p.dist(vertex) > FIT);
        let fixed = net.at_vertex(sys, trace, vertex).unwrap().unwrap();
        for (s, q) in [a, b].into_iter().zip(fixed.q) {
            assert!(net.sheets[s].point(q).unwrap().dist(vertex) <= FIT);
        }
        // A point near the crossing but outside either plane's fit
        // budget cannot become a shared point by moving along the line.
        let off = vertex + (Vec3::X + Vec3::Y) * (tol::LINEAR / 2.);
        assert!(net.at_vertex(sys, trace, off).unwrap().is_none());
        assert!(
            net.at_vertex(sys, trace, vertex + Vec3::Z * (2. * SAME))
                .unwrap()
                .is_none()
        );
    }
    // The opposite corners of the box reach the same world point a
    // full motion apart. Both projections agree there, but their
    // contacts must remain separate.
    let end = Vec3::new(1., 1., 1.);
    let at = |time, axis: Vec3| {
        net.sheets
            .iter()
            .enumerate()
            .find_map(|(i, sh)| {
                let SheetMap::Cap { surface, tau, .. } = &sh.map else {
                    return None;
                };
                let foot = motion.rate(time).0.inverse().point(end);
                let uv = surface.project(foot);
                (*tau == time
                    && sh.point(uv)?.dist(end) <= FIT
                    && surface.normal(uv.x, uv.y).dot(axis).abs() > 0.5)
                    .then_some(i)
            })
            .unwrap()
    };
    let sys = Sys::Cross(at(0., Vec3::X), at(1., Vec3::Y));
    let q = [(at(0., Vec3::X), 0.), (at(1., Vec3::Y), 1.)].map(|(s, t)| {
        let y = motion
            .rate(t)
            .0
            .inverse()
            .point(end - Vec3::Z * (tol::LINEAR / 2.));
        net.inverse(s, t, y, None).unwrap()
    });
    let trace = net.node(sys, q).unwrap();
    assert!(net.at_vertex(sys, trace, end).unwrap().is_none());
}
