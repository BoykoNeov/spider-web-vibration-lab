//! CLI: validate / calibrate / localize / bench / scenario
use spiderweb::*;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cmd = args.first().map(|s| s.as_str()).unwrap_or("help");
    let p = Params::default();
    match cmd {
        "validate" => {
            println!("Spider-web vibration lab v{} — validation anchors", env!("CARGO_PKG_VERSION"));
            println!("web: {} radials, {} rings, R={:.0} mm, c_transverse={:.0} m/s, c_longitudinal={:.0} m/s, dt={:.2} us",
                p.radials, p.rings, p.radius * 1000.0, p.c_transverse(), p.c_longitudinal(),
                Sim::new(p.clone()).dt * 1e6);
            let anchors = validate_inner(&p, !args.iter().any(|a| a == "--quick"));
            let mut passed = 0;
            for a in &anchors {
                let ok = a.pass();
                if ok { passed += 1; }
                println!("[{}] {:52} model={:.5} {}  expected~{:.5}  ({})",
                    if ok { "PASS" } else { "FAIL" }, a.name, a.model, a.unit, a.expected, a.note);
            }
            println!("{}/{} anchors pass", passed, anchors.len());
        }
        "calibrate" => {
            let t = Instant::now();
            let calib = calibrate(&p);
            println!("calibration ({:.2} s): r[m]  trans/long ratio [m/N]", t.elapsed().as_secs_f64());
            for (sec, table) in &calib {
                print!("  sector {:5.0} deg:", sec * 180.0 / std::f64::consts::PI);
                for (r, q) in table {
                    print!("  r={:.3} ratio={:.3}", r, q);
                }
                println!();
            }
        }
        "localize" => {
            let calib = calibrate(&p);
            println!("calib: {:?}", calib);
            println!(" r_true  theta_true  dir_err_deg  dist_err_mm  r_est");
            let mut des = Vec::new();
            let mut res = Vec::new();
            for rf in [0.35, 0.55, 0.75, 0.92] {
                for k in 0..8 {
                    let ang = k as f64 * std::f64::consts::PI / 4.0 + 0.31;
                    let (de, re, _et, er) = localize_test(&p, &calib, rf * p.radius, ang);
                    des.push(de);
                    res.push(re);
                    println!("  {:.3}   {:6.1} deg   {:7.1}      {:7.1}     {:.3}",
                        rf * p.radius, ang * 180.0 / std::f64::consts::PI, de, re * 1000.0, er);
                }
            }
            des.sort_by(|a, b| a.partial_cmp(b).unwrap());
            res.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let n = des.len();
            println!("median dir err {:.1} deg, p90 {:.1} deg; median dist err {:.1} mm, p90 {:.1} mm",
                des[n / 2], des[(n as f64 * 0.9) as usize], res[n / 2] * 1000.0,
                res[(n as f64 * 0.9) as usize] * 1000.0);
        }
        "bench" => {
            let mut sim = Sim::new(p.clone());
            sim.set_source(Source { kind: SourceKind::Prey, ..Default::default() });
            let t = Instant::now();
            sim.advance_sampled(0.2);
            let el = t.elapsed().as_secs_f64();
            println!("nodes={} springs={} dt={:.2} us; 0.2 s physics in {:.3} s wall ({:.1}x real time)",
                sim.n, sim.springs.len(), sim.dt * 1e6, el, 0.2 / el);
            // transverse dipole for comparison
            let (mut sx, mut sy, mut tot) = (0.0, 0.0, 0.0);
            for leg in 0..8 {
                let b = sim.env_trans[leg].sqrt();
                sx += b * sim.leg_angle[leg].cos();
                sy += b * sim.leg_angle[leg].sin();
                tot += b;
            }
            println!("transverse vector-sum theta {:.1} conf {:.2}",
                sy.atan2(sx) * 180.0 / std::f64::consts::PI,
                (sx * sx + sy * sy).sqrt() / tot.max(1e-18));
            let (th, r, conf, ratio) = sim.estimate();
            println!("estimate theta={:.1} deg r={:.3} m conf={:.2} ratio={:.0}",
                th * 180.0 / std::f64::consts::PI, r, conf, ratio);
        }
        "scenario" => {
            // CSV time series of leg envelopes for a struggling prey
            let mut sim = Sim::new(p.clone());
            sim.calib = calibrate(&p);
            sim.set_source(Source { kind: SourceKind::Prey, impact_v: 0.8, ..Default::default() });
            println!("t,est_theta_deg,est_r_m,conf,max_z_mm,env_long_max_uN,env_trans_max_um");
            for i in 0..25 {
                sim.advance_sampled(0.01);
                let (th, r, conf, _) = sim.estimate();
                let el = sim.env_long.iter().map(|v| v.sqrt()).fold(0.0, f64::max);
                let et = sim.env_trans.iter().map(|v| v.sqrt()).fold(0.0, f64::max);
                println!("{:.2},{:.1},{:.3},{:.2},{:.2},{:.1},{:.1}",
                    (i + 1) as f64 * 0.01, th * 180.0 / std::f64::consts::PI, r, conf,
                    sim.max_z() * 1000.0, el * 1e6, et * 1e6);
            }
        }
        "legs" => {
            // diagnostic: leg envelope pattern for a prey at a known spot
            let ang: f64 = args.get(1).and_then(|v| v.parse().ok()).unwrap_or(30.0);
            let rf: f64 = args.get(2).and_then(|v| v.parse().ok()).unwrap_or(0.65);
            let mut p = p.clone();
            let mut freq = 35.0f64;
            let mut kind = SourceKind::Prey;
            for kv in args.iter().skip(3) {
                let mut it = kv.splitn(2, '=');
                let (k, v) = (it.next().unwrap_or(""), it.next().unwrap_or(""));
                let fv: f64 = v.parse().unwrap_or(0.0);
                match k {
                    "gravity" => p.gravity = fv > 0.5,
                    "spider_mg" => p.spider_mass = fv * 1e-6,
                    "hub_damp" => p.hub_damp = fv,
                    "sensor_ring" => p.sensor_ring = fv as usize,
                    "freq" => freq = fv,
                    "buzz" => kind = SourceKind::Buzz,
                    "air" => p.air_damp = fv,
                    "zeta_r" => p.zeta_radial = fv,
                    "tension" => p.radial_tension = fv * 1e-6,
                    "signal" => { p.signal_thread = fv > 0.5; p.free_sector = fv > 0.5; }
                    "failure" => p.failure = fv > 0.5,
                    _ => {}
                }
            }
            let mut sim = Sim::new(p.clone());
            let a = ang * std::f64::consts::PI / 180.0;
            sim.set_source(Source { kind, freq,
                x: rf * p.radius * a.cos(), y: rf * p.radius * a.sin(),
                impact_v: 0.0, ..Default::default() });
            sim.advance_sampled(0.15);
            for leg in 0..8 {
                println!("leg {} angle {:7.1} radial {:2} env_long {:8.2} uN env_trans {:8.1} um",
                    leg, sim.leg_angle[leg] * 180.0 / std::f64::consts::PI, sim.leg_radial[leg],
                    sim.env_long[leg].sqrt() * 1e6, sim.env_trans[leg].sqrt() * 1e6);
            }
            // transverse dipole for comparison
            let (mut sx, mut sy, mut tot) = (0.0, 0.0, 0.0);
            for leg in 0..8 {
                let b = sim.env_trans[leg].sqrt();
                sx += b * sim.leg_angle[leg].cos();
                sy += b * sim.leg_angle[leg].sin();
                tot += b;
            }
            println!("transverse vector-sum theta {:.1} conf {:.2}",
                sy.atan2(sx) * 180.0 / std::f64::consts::PI,
                (sx * sx + sy * sy).sqrt() / tot.max(1e-18));
            let (th, r, conf, ratio) = sim.estimate();
            println!("true theta {:.0} r {:.3}; est theta {:.1} r {:.3} conf {:.2} ratio {:.2}",
                ang, rf * p.radius, th * 180.0 / std::f64::consts::PI, r, conf, ratio);
        }
        "templates" => {
            // print the default template library as Rust source
            let templates = build_templates(&p);
            println!("/// Default template library for the default web, measured");
            println!("/// 2026-12-15 (`spiderweb templates` regenerates it).");
            println!("pub fn default_templates() -> Vec<Template> {{");
            println!("    vec![");
            for t in &templates {
                let pat: Vec<String> = t.pattern.iter().map(|v| format!("{:.4}", v)).collect();
                println!("        Template {{ theta: {:.6}, r: {:.4}, pattern: [{}] }},",
                    t.theta, t.r, pat.join(", "));
            }
            println!("    ]");
            println!("}}");
        }
        "localize-template" => {
            // estimator modes on a grid, sharing each simulation;
            // uses shipped default templates + calibration unless --build
            let build = args.iter().any(|a| a == "--build");
            let templates = if build { build_templates(&p) } else { default_templates() };
            let calib = if build { calibrate(&p) } else { default_calib() };
            println!("templates={} calib_sectors={}", templates.len(), calib.len());
            let mut des: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
            let mut res: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
            for rf in [0.45, 0.7, 0.9] {
                for k in 0..8 {
                    let ang = k as f64 * std::f64::consts::PI / 4.0 + 0.31;
                    let mut sim = Sim::new(p.clone());
                    sim.calib = calib.clone();
                    sim.templates = templates.clone();
                    sim.set_source(Source { kind: SourceKind::Prey,
                        x: rf * p.radius * ang.cos(), y: rf * p.radius * ang.sin(),
                        ..Default::default() });
                    sim.advance_sampled(0.10);
                    let mut acc = [(0.0,0.0,0.0,0.0); 3];
                    for _ in 0..15 {
                        sim.advance_sampled(0.01);
                        for mode in 0..3u8 {
                            sim.estimator_mode = mode;
                            let (t, r, conf, _) = sim.estimate();
                            let w = conf.max(0.02);
                            let a = &mut acc[mode as usize];
                            a.0 += w*t.cos(); a.1 += w*t.sin(); a.2 += w*r; a.3 += w;
                        }
                    }
                    for mode in 0..3 {
                        let (sx, sy, sr, sw) = acc[mode];
                        let et = sy.atan2(sx);
                        let mut dth = (et-ang).abs() % (2.0*std::f64::consts::PI);
                        if dth > std::f64::consts::PI { dth = 2.0*std::f64::consts::PI - dth; }
                        des[mode].push(dth*180.0/std::f64::consts::PI);
                        res[mode].push((sr/sw - rf*p.radius).abs()*1000.0);
                    }
                }
            }
            for mode in 0..3 {
                des[mode].sort_by(|a,b| a.partial_cmp(b).unwrap());
                res[mode].sort_by(|a,b| a.partial_cmp(b).unwrap());
                let n = des[mode].len();
                println!("mode {} ({}): median dir err {:.1} deg p90 {:.1}; median dist err {:.0} mm p90 {:.0}",
                    mode, ["dipole","template","fused"][mode],
                    des[mode][n/2], des[mode][(n as f64*0.9) as usize],
                    res[mode][n/2], res[mode][(n as f64*0.9) as usize]);
            }
        }
        "escape" => {
            // strong prey: thread damage + escape timeline
            let force: f64 = args.get(1).and_then(|v| v.parse().ok()).unwrap_or(1.2);
            let mut sim = Sim::new(p.clone());
            sim.set_source(Source { kind: SourceKind::Prey, force: force*1e-3,
                mass: 3.0e-4, impact_v: 1.2, ..Default::default() });
            for i in 0..25 {
                sim.advance_sampled(0.1);
                let max_strain = sim.springs.iter().filter(|sp| sp.alive)
                    .map(|sp| sp.tension / sp.ea).fold(0.0, f64::max);
                println!("t={:.1}s broken={} escape={:.2} escaped={} max_z={:.1}mm max_strain={:.2}",
                    (i+1) as f64*0.1, sim.broken_count, sim.escape_progress,
                    sim.escaped, sim.max_z()*1000.0, max_strain);
                if sim.escaped { break; }
            }
        }
        _ => {
            println!("spiderweb — orb web as a sensor network");
            println!("usage: spiderweb <validate [--quick]|calibrate|localize|localize-template|templates|escape [mN]|bench|scenario|legs>");
            println!("GUI:   spiderweb-gui  (serves the interactive lab on 127.0.0.1)");
        }
    }
}
