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
            let mut mass_mg = 80.0f64;
            let mut dur = 0.15f64;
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
                    "glue" => p.glue = fv > 0.5,
                    "mass_mg" => mass_mg = fv,
                    "dur" => dur = fv,
                    _ => {}
                }
            }
            let mut sim = Sim::new(p.clone());
            let a = ang * std::f64::consts::PI / 180.0;
            sim.set_source(Source { kind, freq, mass: mass_mg * 1e-6,
                x: rf * p.radius * a.cos(), y: rf * p.radius * a.sin(),
                impact_v: 0.0, ..Default::default() });
            sim.advance_sampled(dur);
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
            // (cells measured in parallel; same cells as build_templates)
            let cells: Vec<(f64, f64)> = [0.35, 0.55, 0.75, 0.92].iter()
                .flat_map(|&rf| (0..12).map(move |k|
                    (rf * p.radius, k as f64 * std::f64::consts::PI / 6.0
                        + std::f64::consts::PI / 12.0)))
                .collect();
            let templates: Vec<Template> = std::thread::scope(|scope| {
                let handles: Vec<_> = cells.iter().map(|&(r, theta)| {
                    let p = &p;
                    scope.spawn(move || template_cell(p, r, theta))
                }).collect();
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            println!("/// Default template library for the default web, measured");
            println!("/// 2026-12-21 (`spiderweb templates` regenerates it).");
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

        "hunt" => {
            // turn-and-run hunt: decisions from estimate() only (D15)
            let positions: Vec<(f64, f64)> = [0.55, 0.8].iter()
                .flat_map(|&rf| [25.0f64, 115.0, 205.0, 295.0].iter()
                    .map(move |&deg| (rf, deg)))
                .collect();
            for signal in [false, true] {
                let results: Vec<HuntResult> = std::thread::scope(|scope| {
                    let handles: Vec<_> = positions.iter().map(|&(rf, deg)| {
                        let p = &p;
                        scope.spawn(move || hunt_test(
                            p, rf * p.radius,
                            deg * std::f64::consts::PI / 180.0, signal))
                    }).collect();
                    handles.into_iter().map(|h| h.join().unwrap()).collect()
                });
                let wins = results.iter().filter(|r| r.success).count();
                println!("hunt {}: {}/{} grabbed (grab radius 30 mm; chance ~4%)",
                    if signal { "signal-thread" } else { "on-hub fused " },
                    wins, results.len());
                for (i, r) in results.iter().enumerate() {
                    println!("  r={:.2}R theta={:5.0} deg  {}  dir_err={:5.1} deg  pos_err={:5.0} mm  conf={:.2}  t={:.2}s escape={:.2}",
                        positions[i].0, positions[i].1,
                        if r.success { "GRAB" } else if r.outcome == 3 { "ESCAPED" } else { "miss" },
                        r.dir_err_deg, r.pos_err_mm, r.conf, r.time_s, r.escape_progress);
                }
            }
        }
        "geometry" => {
            // geometry sweep: dipole direction error vs silk length (D16)
            let mut configs = Vec::new();
            for &radials in &[16usize, 22, 28, 36] {
                for &rings in &[12usize, 17, 22] {
                    for &sector in &[false, true] {
                        configs.push((radials, rings, sector));
                    }
                }
            }
            let mut results: Vec<GeometryResult> = std::thread::scope(|scope| {
                let handles: Vec<_> = configs.iter().map(|&(radials, rings, sector)| {
                    let p = &p;
                    scope.spawn(move || geometry_cell(p, radials, rings, sector))
                }).collect();
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            results.sort_by(|a, b| a.silk_m.partial_cmp(&b.silk_m).unwrap());
            let pareto = pareto_front(&results);
            println!("geometry sweep: dipole median direction error (8 positions) vs total silk length");
            println!(" radials rings sector  silk_m  radial_m spiral_m  med_err_deg mean_err_deg  pareto");
            for (r, &par) in results.iter().zip(&pareto) {
                println!("  {:5}  {:4}  {:5}  {:6.2}  {:7.2}  {:7.2}    {:7.1}     {:7.1}    {}",
                    r.radials, r.rings, r.free_sector, r.silk_m,
                    r.radial_silk_m, r.spiral_silk_m,
                    r.median_dir_err_deg, r.mean_dir_err_deg,
                    if par { "*" } else { "" });
            }
            let best = results.iter()
                .min_by(|a, b| a.median_dir_err_deg.partial_cmp(&b.median_dir_err_deg).unwrap())
                .unwrap();
            let worst = results.iter()
                .max_by(|a, b| a.median_dir_err_deg.partial_cmp(&b.median_dir_err_deg).unwrap())
                .unwrap();
            println!("best: {} radials x {} rings sector={} med err {:.1} deg at {:.2} m silk",
                best.radials, best.rings, best.free_sector,
                best.median_dir_err_deg, best.silk_m);
            println!("worst: {} radials x {} rings sector={} med err {:.1} deg at {:.2} m silk",
                worst.radials, worst.rings, worst.free_sector,
                worst.median_dir_err_deg, worst.silk_m);
            if let Some(cheap) = results.iter()
                .filter(|r| r.median_dir_err_deg <= best.median_dir_err_deg + 5.0)
                .min_by(|a, b| a.silk_m.partial_cmp(&b.silk_m).unwrap())
            {
                println!("cheapest within 5 deg of best: {}x{} sector={} {:.1} deg at {:.2} m silk",
                    cheap.radials, cheap.rings, cheap.free_sector,
                    cheap.median_dir_err_deg, cheap.silk_m);
            }
        }
        "classify" => {
            // rule-based source classification from leg signal (D17)
            let verbose = args.iter().any(|a| a == "--verbose");
            let cells: Vec<(u8, usize)> = (0..6u8)
                .flat_map(|k| (0..3usize).map(move |v| (k, v)))
                .collect();
            let results: Vec<Classification> = std::thread::scope(|scope| {
                let handles: Vec<_> = cells.iter().map(|&(k, v)| {
                    let p = &p;
                    scope.spawn(move || classify_cell(p, k, v))
                }).collect();
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            let mut matrix = [[0usize; 6]; 6];
            let mut correct = 0;
            for (i, c) in results.iter().enumerate() {
                let true_id = cells[i].0 as usize;
                matrix[true_id][c.kind_id as usize] += 1;
                if c.kind_id as usize == true_id { correct += 1; }
                if verbose {
                    let f = &c.features;
                    println!("true={:7} var={} pred={:7} conf={:.2} hp_rms={:7.2}um raw={:6.2}um peak={:5.0}Hz cent={:5.0} bw={:5.0} low={:.2} high={:.2} peakfrac={:.2} burst={:.2} crest={:.1} env={:.1}uN longpeak={:5.0}Hz/{:.2} longhp={:.2}uN envtrans={:.2}um",
                        class_name(cells[i].0), cells[i].1, c.name, c.confidence,
                        f.rms_un, f.raw_rms_um, f.peak_hz, f.centroid_hz, f.bandwidth_hz,
                        f.low_frac, f.high_frac, f.peak_frac, f.burstiness,
                        f.crest, f.env_long_un, f.long_peak_hz, f.long_peak_frac,
                        f.long_hp_rms_un, f.env_trans_mean_um);
                }
            }
            println!("classification accuracy {}/{} = {:.0}%",
                correct, results.len(), 100.0 * correct as f64 / results.len() as f64);
            println!("confusion (rows=true, cols=pred): silence prey buzz mate wind rain");
            for k in 0..6u8 {
                println!("  {:7} {:?}", class_name(k), matrix[k as usize]);
            }
        }
        "glue" => {
            // glue-droplet viscoelastic spiral: transfer vs frequency (D20)
            println!("buzz transfer at 0.75R (80 mg source, 0.35 mN):");
            println!(" freq_Hz  glue  env_trans_um  env_long_uN  trans_atten_dB_vs_30Hz");
            let jobs: Vec<(bool, f64)> = [false, true].iter()
                .flat_map(|&g| [30.0, 60.0, 120.0, 180.0, 240.0].iter()
                    .map(move |&f| (g, f)))
                .collect();
            let rows: Vec<(f64, f64)> = std::thread::scope(|scope| {
                let handles: Vec<_> = jobs.iter().map(|&(glue, freq)| {
                    let p = &p;
                    scope.spawn(move || buzz_transfer(p, freq, glue))
                }).collect();
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            for (i, &(glue, freq)) in jobs.iter().enumerate() {
                let et30 = rows[if glue { 5 } else { 0 }].0;
                let (et, el) = rows[i];
                println!("  {:5.0}   {:5}   {:9.2}    {:8.2}     {:7.1}",
                    freq, glue, et * 1e6, el * 1e6,
                    -20.0 * (et / et30.max(1e-18)).log10());
            }
        }
        _ => {
            println!("spiderweb — orb web as a sensor network");
            println!("usage: spiderweb <validate [--quick]|calibrate|localize|localize-template|templates|escape [mN]|hunt|geometry|classify [--verbose]|glue|bench|scenario|legs>");
            println!("GUI:   spiderweb-gui  (serves the interactive lab on 127.0.0.1)");
        }
    }
}
