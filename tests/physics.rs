use spiderweb::*;

fn prey_at(x: f64, y: f64) -> Source {
    Source { kind: SourceKind::Prey, x, y, ..Default::default() }
}

fn max_leg_un(sim: &Sim) -> f64 {
    sim.env_long.iter().fold(0.0f64, |m, v| m.max(v.sqrt())) * 1e6
}

#[test]
fn quick_validation_anchors_pass() {
    for a in validate_inner(&Params::default(), false) {
        assert!(a.pass(), "{}: {} vs {} {}", a.name, a.model, a.expected, a.unit);
    }
}

#[test]
fn resting_web_is_in_equilibrium() {
    // the sag of the spider must be solved, not still developing: it once
    // put 20 uN of drift on legs whose real signals are below 1 uN
    for p in [
        Params::default(),
        Params { spider_mass: 8.0e-4, ..Params::default() },
        Params { humidity: 1.0, ..Params::default() },
        Params { signal_thread: true, free_sector: true, ..Params::default() },
    ] {
        let mut sim = Sim::new(p);
        let start = sim.pos.clone();
        sim.advance_sampled(0.1);
        assert!(max_leg_un(&sim) < 1e-3, "leg signal {} uN in silence", max_leg_un(&sim));
        let moved = sim.pos.iter().zip(&start)
            .map(|(a, b)| (0..3).map(|c| (a[c] - b[c]).abs()).fold(0.0, f64::max))
            .fold(0.0, f64::max);
        assert!(moved < 1e-7, "resting web moved {moved} m");
    }
}

#[test]
fn threads_never_push() {
    let mut sim = Sim::new(Params { spider_mass: 8.0e-4, ..Params::default() });
    assert!(sim.slack_radials() > 0, "a heavy spider should slacken lower radials");
    sim.set_source(Source { impact_v: 0.8, ..prey_at(0.09, 0.05) });
    for _ in 0..20 {
        sim.advance_sampled(0.002);
        assert!(sim.springs.iter().all(|s| s.tension >= 0.0));
    }
}

#[test]
fn stable_at_parameter_extremes() {
    let combos = [
        (0.5e9, 1.0, 3.0e-4, 28, 0.16),
        (2.0e9, 1.0, 3.0e-4, 28, 0.16),
        (14.0e9, 0.0, 12.0e-4, 40, 0.08),
        (6.0e9, 0.0, 0.6e-4, 12, 0.30),
        (0.5e9, 0.0, 12.0e-4, 28, 0.16), // overstressed: threads snap
    ];
    par_map(&combos, |&(e, humidity, tension, radials, radius)| {
        let mut sim = Sim::new(Params {
            radial_e: e, humidity, radial_tension: tension, radials, radius,
            ..Params::default()
        });
        sim.set_source(Source { impact_v: 0.8, ..prey_at(0.4 * radius, 0.4 * radius) });
        sim.advance_sampled(0.1);
        assert!(sim.energy().is_finite());
        assert!(sim.max_z() < radius, "E={e:e} h={humidity}: max_z {}", sim.max_z());
    });
}

#[test]
fn source_attaches_where_it_is_placed() {
    let p = Params::default();
    let mut sim = Sim::new(p.clone());
    for k in 0..40 {
        let (r, a) = (p.radius * (0.15 + 0.02 * k as f64), 0.7 * k as f64);
        sim.set_source(prey_at(r * a.cos(), r * a.sin()));
        let (mut x, mut y, mut m) = (0.0, 0.0, 0.0);
        for i in 0..sim.n {
            let dm = sim.mass[i] - sim.base_mass[i];
            x += dm * sim.home[i][0];
            y += dm * sim.home[i][1];
            m += dm;
        }
        assert!((m - 8.0e-5).abs() < 1e-12);
        let err = (x / m - r * a.cos()).hypot(y / m - r * a.sin());
        assert!(err < 0.004, "attached {:.1} mm from ({r:.3}, {a:.1})", err * 1e3);
    }
}

#[test]
fn direction_cues_point_at_prey() {
    let p = Params::default();
    let libs = [
        Library::default().with_mode(0),
        Library::default().with_mode(1),
        Library::default().with_mode(2),
    ];
    let spots = [(0.4, 0.9), (0.65, 2.3), (0.65, 3.9), (0.85, 5.5)];
    let res = par_map(&spots, |&(rf, a)| localize_test(&p, &libs, rf * p.radius, a));
    for (spot, modes) in spots.iter().zip(&res) {
        for (mode, l) in modes.iter().enumerate() {
            assert!(l.dir_err_deg < 20.0, "{spot:?} mode {mode}: {:.1} deg", l.dir_err_deg);
        }
    }
}

#[test]
fn shipped_library_matches_the_physics() {
    // fails when the physics changes without `spiderweb templates`
    let p = Params::default();
    let lib = default_templates();
    assert_eq!(lib.len(), template_grid().len());
    par_map(&[5usize, 50, 90], |&i| {
        let (rf, theta) = template_grid()[i];
        let fresh = template_cell(&p, rf * p.radius, theta);
        for (a, b) in fresh.pattern.iter().zip(&lib[i].pattern) {
            assert!((a - b).abs() < 0.02, "template {i} is stale: {a} vs {b}");
        }
    });
}

#[test]
fn transverse_contrast_ignores_source_strength() {
    let contrast = |force: f64| {
        let mut sim = Sim::new(Params::default());
        sim.set_source_settled(Source { force, ..prey_at(0.07, 0.04) });
        sim.advance_sampled(0.2);
        sim.cues().4
    };
    let c = par_map(&[1.0e-4, 3.5e-4], |&f| contrast(f));
    assert!((c[0] / c[1] - 1.0).abs() < 0.15, "contrast {} vs {}", c[0], c[1]);
}

#[test]
fn supercontraction_slows_waves() {
    let dry = Params::default();
    let wet = Params { humidity: 1.0, ..dry.clone() };
    assert!(wet.c_longitudinal() < 0.5 * dry.c_longitudinal());
    assert!(wet.c_transverse() < dry.c_transverse());
}

#[test]
fn cut_radial_kills_its_tension() {
    let mut sim = Sim::new(Params::default());
    let rad = sim.cut_radial(0.0) as i32;
    sim.set_source(Source { impact_v: 0.5, ..prey_at(0.11, 0.0) });
    sim.advance_sampled(0.05);
    let beyond = sim.p.sensor_ring() as i32;
    assert!(sim.springs.iter()
        .filter(|s| s.radial_idx == rad && s.ring_idx >= beyond)
        .all(|s| !s.alive && s.tension == 0.0));
    sim.reset();
    assert!(sim.springs.iter().all(|s| s.alive));
    sim.advance_sampled(0.01);
    assert!(sim.energy().is_finite());
}

#[test]
fn signal_thread_loses_direction_but_not_the_signal() {
    let p = Params { signal_thread: true, free_sector: true, ..Params::default() };
    let mut sim = Sim::new(p);
    let retreat = sim.pos[sim.spider_node];
    sim.set_source_settled(prey_at(0.09, 0.05));
    sim.advance_sampled(0.15);
    assert_eq!(sim.estimate().2, 0.0, "one thread must not yield direction");
    assert!(max_leg_un(&sim) > 1e-3, "signal {} uN", max_leg_un(&sim));
    assert_eq!(sim.pos[sim.spider_node], retreat, "the spider sits in its retreat");
}

#[test]
fn strong_prey_escapes_and_a_new_one_starts_fresh() {
    let mut sim = Sim::new(Params::default());
    sim.set_source(Source { force: 2.0e-3, mass: 3.0e-4, impact_v: 1.2, ..prey_at(0.09, 0.05) });
    for _ in 0..40 {
        sim.advance_sampled(0.1);
        if sim.escaped {
            break;
        }
    }
    assert!(sim.escaped && sim.broken_count > 0);
    sim.set_source(prey_at(-0.05, 0.05));
    assert!(!sim.escaped && sim.escape_progress == 0.0);
    assert!(sim.start_hunt());
    sim.advance_sampled(0.02);
    assert_eq!(sim.hunt.state, 1, "hunt must be listening, not already lost");
}

#[test]
fn hunts_succeed_on_the_hub_and_not_from_the_retreat() {
    let p = Params::default();
    let spots = [(0.4, 25.0f64), (0.4, 160.0), (0.6, 115.0), (0.6, 295.0)];
    let jobs: Vec<_> = [false, true].iter()
        .flat_map(|&s| spots.iter().map(move |&(rf, d)| (s, rf, d)))
        .collect();
    let res = par_map(&jobs, |&(s, rf, d)| hunt_test(&p, rf * p.radius, d.to_radians(), s));
    let wins = |r: &[HuntResult]| r.iter().filter(|h| h.success).count();
    assert!(wins(&res[..4]) >= 3, "on the hub {}/4", wins(&res[..4]));
    assert!(wins(&res[4..]) <= 1, "from the retreat {}/4", wins(&res[4..]));
    assert!(res[4..].iter().all(|h| h.conf == 0.0));
}

#[test]
fn geometry_silk_cost_grows_with_threads() {
    let silk = |radials, rings, free_sector| {
        silk_lengths(&Params { radials, rings, free_sector, ..Params::default() })
    };
    assert!(silk(36, 22, false).0 > 1.5 * silk(16, 12, false).0);
    let (full, sector) = (silk(28, 17, false), silk(28, 17, true));
    assert!(sector.0 < full.0 && sector.2 < full.2);
}

#[test]
fn sensors_do_not_move_with_ring_count() {
    for rings in [10, 12, 17, 22, 26] {
        let p = Params { rings, ..Params::default() };
        let r = p.ring_radius(p.sensor_ring());
        assert!((r - p.sensor_radius).abs() < 0.011, "{rings} rings: sensors at {r}");
    }
}

#[test]
fn spectrum_finds_every_tone() {
    // sparse Goertzel probes used to miss tones between them (150 Hz -> 71)
    for f in (10..400).step_by(7) {
        let x: Vec<f64> = (0..FFT_N)
            .map(|i| 3.0 * (2.0 * std::f64::consts::PI * f as f64 * i as f64 / HIST_FS).sin())
            .collect();
        let bands = band_spectrum(&amplitude_spectrum(&x));
        let pk = (0..BANDS).max_by(|&a, &b| bands[a].total_cmp(&bands[b])).unwrap();
        assert!((band_freq(pk) / f as f64 - 1.0).abs() < 0.15, "{f} Hz -> {}", band_freq(pk));
        assert!(bands[pk] > 2.4 && bands[pk] < 3.1, "{f} Hz amplitude {}", bands[pk]);
    }
}

#[test]
fn classifier_rules_on_synthetic_signals() {
    let n = 512;
    let sine = |f: f64, a: f64| -> Vec<f64> {
        (0..n).map(|i| a * (2.0 * std::f64::consts::PI * f * i as f64 / 1000.0).sin()).collect()
    };
    let id = |x: &[f64]| classify_signal(x, x, 1.0, 1.0).kind_id;
    assert_eq!(id(&vec![0.0; n]), 0, "silence");
    assert_eq!(id(&sine(150.0, 5.0)), 2, "buzz tone");
    assert_eq!(id(&sine(4.0, 40.0)), 4, "wind sway");
    let bursts: Vec<f64> = sine(35.0, 5.0).iter().enumerate()
        .map(|(i, v)| if (i / 230) % 3 == 2 { 0.1 * v } else { *v })
        .collect();
    assert_eq!(id(&bursts), 1, "prey bursts");
    let mut spikes = vec![0.0; n];
    for i in [60, 290, 401] {
        spikes[i] = 20.0;
    }
    assert_eq!(id(&spikes), 5, "rain spikes");
}

#[test]
fn classifier_recognises_simulated_sources() {
    let p = Params::default();
    let cells: Vec<(u8, usize)> = (1..6u8).map(|k| (k, 1)).collect();
    for (&(k, _), c) in cells.iter().zip(par_map(&cells, |&(k, v)| classify_cell(&p, k, v))) {
        assert_eq!(c.kind_id, k, "{} read as {}", class_name(k), c.name);
    }
}
