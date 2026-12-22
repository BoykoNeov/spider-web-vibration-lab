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

#[test]
fn hunt_grabs_from_estimate_only() {
    // standard prey at a well-estimated position: turn-and-run should grab
    let p = Params::default();
    let r = hunt_test(&p, 0.55 * p.radius, 115.0 * std::f64::consts::PI / 180.0, false);
    assert!(r.success, "hunt missed: dir_err {:.1} pos_err {:.0}mm conf {:.2}",
        r.dir_err_deg, r.pos_err_mm, r.conf);
}

#[test]
fn hunt_signal_thread_confidence_collapses() {
    let p = Params::default();
    let on_hub = hunt_test(&p, 0.65 * p.radius, 0.52, false);
    let signal = hunt_test(&p, 0.65 * p.radius, 0.52, true);
    assert!(signal.conf < on_hub.conf,
        "signal conf {:.2} should be below on-hub {:.2}", signal.conf, on_hub.conf);
}

#[test]
fn geometry_silk_cost_grows_with_threads() {
    let mut small = Params::default();
    small.radials = 16;
    small.rings = 12;
    let mut big = Params::default();
    big.radials = 36;
    big.rings = 22;
    let (s_small, _, _) = silk_lengths(&small);
    let (s_big, _, _) = silk_lengths(&big);
    assert!(s_big > s_small * 1.5, "silk {s_small:.2} -> {s_big:.2} m");
    // free sector removes spiral silk
    let mut sector = Params::default();
    sector.free_sector = true;
    let (s_sector, _, spi_sector) = silk_lengths(&sector);
    let (s_full, _, spi_full) = silk_lengths(&Params::default());
    assert!(s_sector < s_full && spi_sector < spi_full);
}

#[test]
fn classifier_rules_on_synthetic_signals() {
    // 1 s at 1 kHz synthetic leg signals with known character
    let n = 1000;
    let sine = |f: f64, a: f64| -> Vec<f64> {
        (0..n).map(|i| a * (2.0 * std::f64::consts::PI * f * i as f64 / 1000.0).sin()).collect()
    };
    assert_eq!(classify_signal(&vec![0.0; n], &vec![0.0; n], 0.0, 0.0).kind_id, 0, "silence");
    assert_eq!(classify_signal(&sine(150.0, 5.0), &sine(150.0, 5.0), 10.0, 0.5).kind_id, 2, "buzz tone");
    assert_eq!(classify_signal(&sine(3.0, 5.0), &sine(3.0, 5.0), 10.0, 2.0).kind_id, 4, "wind low-freq");
    // burst-gated 35 Hz struggle
    let prey: Vec<f64> = (0..n).map(|i| {
        let gate = if (i / 230) % 3 == 2 { 0.1 } else { 1.0 };
        gate * 5.0 * (2.0 * std::f64::consts::PI * 35.0 * i as f64 / 1000.0).sin()
    }).collect();
    assert_eq!(classify_signal(&prey, &prey, 10.0, 2.0).kind_id, 1, "prey bursts");
}

#[test]
fn glue_attenuates_high_frequency_transverse_transfer() {
    let p = Params::default();
    let (et_lo, _) = buzz_transfer(&p, 30.0, true);
    let (et_hi, _) = buzz_transfer(&p, 180.0, true);
    assert!(et_hi < 0.6 * et_lo, "transfer 30Hz {et_lo:e} 180Hz {et_hi:e}");
    // estimator still sane with glue microstructure on (default)
    let mut sim = Sim::new(p.clone());
    assert!(sim.p.glue);
    sim.set_source(Source { kind: SourceKind::Prey, x: 0.09, y: 0.05, ..Default::default() });
    sim.advance_sampled(0.15);
    let (theta, _r, conf, _) = sim.estimate();
    let true_theta = 0.05f64.atan2(0.09);
    assert!((theta - true_theta).abs() < 0.5, "theta {theta} vs {true_theta}");
    assert!(conf > 0.2);
}
