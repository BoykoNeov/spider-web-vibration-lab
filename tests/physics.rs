use spiderweb::*;

#[test]
fn wave_speeds_order_of_magnitude_apart() {
    let p = Params::default();
    let ratio = p.c_longitudinal() / p.c_transverse();
    assert!(ratio > 6.0 && ratio < 25.0, "ratio {ratio}");
    assert!(p.c_transverse() > 60.0 && p.c_transverse() < 400.0);
}

#[test]
fn web_is_stable_and_settles() {
    let mut sim = Sim::new(Params::default());
    sim.advance(0.05);
    assert!(sim.max_z() < 0.001, "max_z {}", sim.max_z());
    assert!(sim.energy().is_finite());
}

#[test]
fn prey_excitation_reaches_legs() {
    let mut sim = Sim::new(Params::default());
    sim.set_source(Source { kind: SourceKind::Prey, impact_v: 0.8, ..Default::default() });
    sim.advance_sampled(0.12);
    let el = sim.env_long.iter().map(|v| v.sqrt()).fold(0.0, f64::max);
    assert!(el > 1e-6, "leg delta-tension RMS {el} N too small");
}

#[test]
fn direction_estimate_points_at_prey() {
    let p = Params::default();
    let calib = calibrate(&p);
    // ratio must fall with distance for the estimator to work
    for (_, table) in &calib {
        for w in table.windows(2) {
            assert!(w[1].1 < w[0].1 * 1.3, "calib not monotone-ish: {:?}", calib);
        }
    }
    let (de, _re, _, _) = localize_test(&p, &calib, 0.65 * p.radius, 0.9);
    assert!(de < 25.0, "direction error {de} deg");
}

#[test]
fn supercontraction_slows_waves() {
    let dry = Params::default();
    let mut wet = dry.clone();
    wet.humidity = 1.0;
    assert!(wet.c_longitudinal() < 0.5 * dry.c_longitudinal());
    assert!(wet.c_transverse() < dry.c_transverse());
}

#[test]
fn cut_radial_kills_its_tension() {
    let mut sim = Sim::new(Params::default());
    let rad = sim.cut_radial(0.0);
    sim.set_source(Source {
        kind: SourceKind::Prey, x: 0.11, y: 0.0, impact_v: 0.5, ..Default::default()
    });
    sim.advance_sampled(0.05);
    let dead = sim.springs.iter()
        .filter(|s| s.radial_idx == rad as i32 && s.ring_idx >= 2)
        .all(|s| !s.alive && s.tension == 0.0);
    assert!(dead);
    assert!(sim.energy().is_finite());
}

#[test]
fn default_templates_present_and_match() {
    let templates = default_templates();
    assert_eq!(templates.len(), 48);
    let mut sim = Sim::new(Params::default());
    sim.set_source(Source { kind: SourceKind::Prey,
        x: 0.09, y: 0.05, ..Default::default() });
    sim.advance_sampled(0.15);
    let (theta, _r, conf) = sim.estimate_template();
    let true_theta = 0.05f64.atan2(0.09);
    assert!((theta - true_theta).abs() < 0.35, "theta {theta} vs {true_theta}");
    assert!(conf > 0.3);
}

#[test]
fn signal_thread_loses_direction() {
    let mut p = Params::default();
    p.signal_thread = true;
    p.free_sector = true;
    let mut sim = Sim::new(p);
    sim.set_source(Source { kind: SourceKind::Prey,
        x: 0.09, y: 0.05, ..Default::default() });
    sim.advance_sampled(0.15);
    let (_t, _r, conf, _ratio) = sim.estimate();
    assert!(conf < 0.15, "single thread must not yield direction, conf={conf}");
    // but the signal itself arrives
    assert!(sim.env_long[0].sqrt() > 1e-6);
}

#[test]
fn extreme_load_breaks_threads_and_prey_escapes() {
    let mut sim = Sim::new(Params::default());
    sim.set_source(Source { kind: SourceKind::Prey, force: 2.0e-3,
        mass: 6.0e-4, impact_v: 2.0, ..Default::default() });
    sim.advance_sampled(0.3);
    assert!(sim.escape_progress > 0.0);
    assert!(sim.energy().is_finite());
}
