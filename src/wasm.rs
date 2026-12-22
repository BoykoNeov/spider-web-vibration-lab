//! Hand-written WASM exports: zero imports, no wasm-bindgen.
//! Stateful: JS calls web_init(...), web_set_source(...), web_step(ms),
//! then reads the dynamic buffer (layout documented in ui.html).

use crate::{calibrate, Params, Sim, Source, SourceKind};
use std::f64::consts::PI;

static mut SIM: Option<Sim> = None;
static mut BUFFER: [f64; 65536] = [0.0; 65536];
static mut LEN: usize = 0;

fn sim() -> &'static mut Sim {
    unsafe {
        let s = &mut *std::ptr::addr_of_mut!(SIM);
        if s.is_none() {
            *s = Some(Sim::new(Params::default()));
        }
        s.as_mut().unwrap()
    }
}

/// Initialise / rebuild the web. Returns node count.
#[no_mangle]
pub extern "C" fn web_init(
    radials: f64,
    rings: f64,
    radius_mm: f64,
    tension_un: f64,
    e_gpa: f64,
    zeta_spiral: f64,
    humidity: f64,
    free_sector: f64,
    gravity: f64,
    signal_thread: f64,
    failure: f64,
    glue: f64,
) -> f64 {
    let mut p = Params::default();
    p.radials = (radials as usize).clamp(8, 48);
    p.rings = (rings as usize).clamp(6, 26);
    p.radius = (radius_mm / 1000.0).clamp(0.05, 0.45);
    p.radial_tension = (tension_un * 1e-6).clamp(2e-5, 3e-3);
    p.radial_e = (e_gpa * 1e9).clamp(5e8, 2e10);
    p.zeta_spiral = zeta_spiral.clamp(0.01, 1.2);
    p.humidity = humidity.clamp(0.0, 1.0);
    p.free_sector = free_sector > 0.5;
    p.gravity = gravity > 0.5;
    p.signal_thread = signal_thread > 0.5;
    p.failure = failure > 0.5;
    p.glue = glue > 0.5;
    // keep any previous calibration (it is re-run on demand)
    let old = unsafe {
        (&*std::ptr::addr_of!(SIM)).as_ref()
            .map(|s| (s.calib.clone(), s.calib_done, s.templates.clone(), s.estimator_mode))
    };
    let mut s = Sim::new(p);
    if let Some((c, done, templates, mode)) = old {
        s.calib = c;
        s.calib_done = done;
        if !templates.is_empty() {
            s.templates = templates;
        }
        s.estimator_mode = mode;
    }
    let n = s.n;
    unsafe {
        *std::ptr::addr_of_mut!(SIM) = Some(s);
    }
    n as f64
}

/// kind: 0 none, 1 prey, 2 buzz, 3 mate, 4 wind, 5 rain, 6 pluck
#[no_mangle]
pub extern "C" fn web_set_source(
    kind: f64,
    x_mm: f64,
    y_mm: f64,
    mass_mg: f64,
    freq: f64,
    force_mn: f64,
    impact_v: f64,
) {
    let kind = match kind as i32 {
        1 => SourceKind::Prey,
        2 => SourceKind::Buzz,
        3 => SourceKind::Mate,
        4 => SourceKind::Wind,
        5 => SourceKind::Rain,
        6 => SourceKind::Pluck,
        _ => SourceKind::None,
    };
    sim().set_source(Source {
        kind,
        x: x_mm / 1000.0,
        y: y_mm / 1000.0,
        mass: mass_mg * 1e-6,
        freq,
        force: force_mn * 1e-3,
        impact_v,
    });
}

#[no_mangle]
pub extern "C" fn web_reset() {
    let s = sim();
    s.heal();
    s.reset();
}

#[no_mangle]
pub extern "C" fn web_cut(angle_deg: f64) -> f64 {
    sim().cut_radial(angle_deg * PI / 180.0) as f64
}

/// Advance physics by `ms` milliseconds of simulated time (sampled sensors).
#[no_mangle]
pub extern "C" fn web_step(ms: f64) {
    sim().advance_sampled((ms / 1000.0).clamp(0.0, 0.05));
}

/// Run calibration on the current web parameters. Returns elapsed points.
#[no_mangle]
pub extern "C" fn web_calibrate() -> f64 {
    let p = sim().p.clone();
    let calib = calibrate(&p);
    let s = sim();
    s.calib = calib;
    s.calib_done = true;
    s.calib.len() as f64
}

/// One localisation-sweep cell: standard prey at (r_frac, theta_deg) on a
/// fresh web with current params + calibration. Writes [dir_err_deg,
/// dist_err_mm] into the buffer head and returns 2.
#[no_mangle]
pub extern "C" fn web_sweep_cell(r_frac: f64, theta_deg: f64) -> f64 {
    let (p, calib) = {
        let s = sim();
        (s.p.clone(), s.calib.clone())
    };
    let (de, re, _, _) = crate::localize_test(&p, &calib, r_frac * p.radius, theta_deg * PI / 180.0);
    unsafe {
        let buf = &mut *std::ptr::addr_of_mut!(BUFFER);
        buf[0] = de;
        buf[1] = re * 1000.0;
        *std::ptr::addr_of_mut!(LEN) = 2;
    }
    2.0
}

/// Fill the dynamic buffer and return its pointer.
/// Layout:
/// [0] time s, [1] n_nodes, [2] n_springs, [3] est_theta rad, [4] est_r m,
/// [5] est_conf, [6] ratio, [7] max_z m, [8] c_transverse, [9] c_longitudinal,
/// [10] calib_done, [11] radius m, [12] hub_z m, [13] energy J,
/// [14..22] leg env_long RMS [N], [22..30] leg env_trans RMS [m],
/// [30..38] leg angles rad, [38..46] leg_long inst [N],
/// [46..50] theta_long, conf_long, theta_trans, conf_trans,
/// [50..56] spider x/y, broken, escape progress, escaped, signal mode,
/// [56..72] hunt state/x/y/heading/target_theta/target_r/outcome/attempts/
///   successes, class id/conf/peak_hz/centroid_hz/burstiness, glue flag,
///   hunt confidence,
/// then nodes: x,y,z per node (m),
/// then springs: a, b, kind(0 radial/1 spiral), tension/t0, alive.
#[no_mangle]
pub extern "C" fn web_buffer() -> *const f64 {
    let s = sim();
    let (theta, r, conf, ratio) = s.estimate();
    let mut v: Vec<f64> = Vec::with_capacity(46 + s.n * 3 + s.springs.len() * 5);
    v.push(s.time);
    v.push(s.n as f64);
    v.push(s.springs.len() as f64);
    v.push(theta);
    v.push(r);
    v.push(conf);
    v.push(ratio);
    v.push(s.max_z());
    v.push(s.p.c_transverse());
    v.push(s.p.c_longitudinal());
    v.push(if s.calib_done { 1.0 } else { 0.0 });
    v.push(s.p.radius);
    v.push(s.pos[0][2]);
    v.push(s.energy());
    for leg in 0..8 {
        v.push(s.env_long[leg].sqrt());
    }
    for leg in 0..8 {
        v.push(s.env_trans[leg].sqrt());
    }
    for leg in 0..8 {
        v.push(s.leg_angle[leg]);
    }
    for leg in 0..8 {
        v.push(s.leg_long[leg]);
    }
    let (th_l, conf_l, th_t, conf_t, _) = s.cues();
    v.push(th_l);
    v.push(conf_l);
    v.push(th_t);
    v.push(conf_t);
    // [50..56] spider x, spider y, broken threads, escape progress,
    // escaped flag, signal-thread mode
    v.push(s.pos[s.spider_node][0]);
    v.push(s.pos[s.spider_node][1]);
    v.push(s.broken_count as f64);
    v.push(s.escape_progress);
    v.push(if s.escaped { 1.0 } else { 0.0 });
    v.push(if s.p.signal_thread { 1.0 } else { 0.0 });
    // [56..72] hunt + classification + glue
    v.push(s.hunt.state as f64);
    v.push(s.hunt.x);
    v.push(s.hunt.y);
    v.push(s.hunt.heading);
    v.push(s.hunt.target_theta);
    v.push(s.hunt.target_r);
    v.push(s.hunt.outcome as f64);
    v.push(s.hunt.attempts as f64);
    v.push(s.hunt.successes as f64);
    let class = s.classify();
    v.push(class.kind_id as f64);
    v.push(class.confidence);
    v.push(class.features.peak_hz);
    v.push(class.features.centroid_hz);
    v.push(class.features.burstiness);
    v.push(if s.p.glue { 1.0 } else { 0.0 });
    v.push(s.hunt.conf);
    for i in 0..s.n {
        v.push(s.pos[i][0]);
        v.push(s.pos[i][1]);
        v.push(s.pos[i][2]);
    }
    for sp in &s.springs {
        v.push(sp.a as f64);
        v.push(sp.b as f64);
        v.push(match sp.kind {
            crate::SpringKind::Radial => 0.0,
            crate::SpringKind::Spiral => 1.0,
        });
        v.push(if sp.t0 > 0.0 { sp.tension / sp.t0 } else { 0.0 });
        v.push(if sp.alive { 1.0 } else { 0.0 });
    }
    unsafe {
        let buf = &mut *std::ptr::addr_of_mut!(BUFFER);
        let n = v.len().min(buf.len());
        buf[..n].copy_from_slice(&v[..n]);
        *std::ptr::addr_of_mut!(LEN) = n;
        buf.as_ptr()
    }
}

#[no_mangle]
pub extern "C" fn web_len() -> f64 {
    unsafe { *std::ptr::addr_of!(LEN) as f64 }
}

/// Hub-signal spectrum: 48 Goertzel bins, 2..240 Hz log-spaced.
/// Writes magnitudes into buffer head, returns bin count.
#[no_mangle]
pub extern "C" fn web_spectrum() -> f64 {
    let s = sim();
    let cap = s.hub_hist.len();
    let n = s.hist_n.min(cap);
    if n < 128 {
        unsafe {
            let buf = &mut *std::ptr::addr_of_mut!(BUFFER);
            for i in 0..96 { buf[i] = 0.0; }
            *std::ptr::addr_of_mut!(LEN) = 96;
        }
        return 48.0;
    }
    // oldest -> newest (only the filled portion)
    let mut x = vec![0.0; n];
    for i in 0..n {
        x[i] = s.hub_hist[(s.hist_n - n + i) % cap];
    }
    let mean = x.iter().sum::<f64>() / n as f64;
    let fs = 1000.0;
    let bins = 48;
    unsafe {
        let buf = &mut *std::ptr::addr_of_mut!(BUFFER);
        for b in 0..bins {
            let f = 2.0 * (120.0f64).powf(b as f64 / (bins - 1) as f64);
            let w = 2.0 * PI * f / fs;
            let coeff = 2.0 * w.cos();
            let (mut s1, mut s2) = (0.0, 0.0);
            for &v in &x {
                let s0 = (v - mean) + coeff * s1 - s2;
                s2 = s1;
                s1 = s0;
            }
            let power = s1 * s1 + s2 * s2 - coeff * s1 * s2;
            buf[b] = power.max(0.0).sqrt() / n as f64;
            buf[bins + b] = f;
        }
        *std::ptr::addr_of_mut!(LEN) = bins * 2;
        bins as f64
    }
}

/// Pointer to the shared buffer (spectrum / sweep results live at its head).
#[no_mangle]
pub extern "C" fn web_spectrum_ptr() -> *const f64 {
    std::ptr::addr_of!(BUFFER) as *const f64
}

/// Begin chunked calibration: clears the stored table.
#[no_mangle]
pub extern "C" fn web_calib_begin() {
    sim().calib.clear();
}

/// One calibration cell on a fresh web with current params.
/// Returns the transverse/longitudinal ratio.
#[no_mangle]
pub extern "C" fn web_calib_cell(r_frac: f64, theta_deg: f64) -> f64 {
    let p = sim().p.clone();
    crate::calib_cell(&p, r_frac * p.radius, theta_deg * PI / 180.0)
}

/// Store one calibration point (sector_deg, r_m, ratio).
#[no_mangle]
pub extern "C" fn web_calib_add(sector_deg: f64, r_m: f64, ratio: f64) {
    let s = sim();
    let sec = sector_deg * PI / 180.0;
    if let Some(entry) = s.calib.iter_mut().find(|(t, _)| (*t - sec).abs() < 1e-9) {
        entry.1.push((r_m, ratio));
        entry.1.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    } else {
        s.calib.push((sec, vec![(r_m, ratio)]));
    }
}

#[no_mangle]
pub extern "C" fn web_calib_done() {
    sim().calib_done = true;
}

#[no_mangle]
pub extern "C" fn web_set_estimator(mode: f64) {
    sim().estimator_mode = (mode as u8).min(2);
}

#[no_mangle]
pub extern "C" fn web_template_begin() {
    sim().templates.clear();
}

/// Measure one template cell on a fresh web and store it. Returns count.
#[no_mangle]
pub extern "C" fn web_template_cell_add(r_frac: f64, theta_deg: f64) -> f64 {
    let p = sim().p.clone();
    let t = crate::template_cell(&p, r_frac * p.radius, theta_deg * PI / 180.0);
    let s = sim();
    s.templates.push(t);
    s.templates.len() as f64
}

#[no_mangle]
pub extern "C" fn web_template_count() -> f64 {
    sim().templates.len() as f64
}


/// Start the turn-and-run hunt (decisions from estimate() only, D15).
/// Returns 1 if started, 0 if there is no point source to hunt.
#[no_mangle]
pub extern "C" fn web_hunt_start() -> f64 {
    if sim().start_hunt() { 1.0 } else { 0.0 }
}

#[no_mangle]
pub extern "C" fn web_hunt_reset() {
    sim().reset_hunt();
}

/// One geometry-sweep cell on fresh webs with current silk parameters.
/// Writes [median_dir_err_deg, mean_dir_err_deg, silk_m, radial_silk_m,
/// spiral_silk_m, nodes] into the buffer head, returns 6.
#[no_mangle]
pub extern "C" fn web_geometry_cell(radials: f64, rings: f64, free_sector: f64) -> f64 {
    let p = sim().p.clone();
    let r = crate::geometry_cell(
        &p,
        (radials as usize).clamp(8, 48),
        (rings as usize).clamp(6, 26),
        free_sector > 0.5,
    );
    unsafe {
        let buf = &mut *std::ptr::addr_of_mut!(BUFFER);
        buf[0] = r.median_dir_err_deg;
        buf[1] = r.mean_dir_err_deg;
        buf[2] = r.silk_m;
        buf[3] = r.radial_silk_m;
        buf[4] = r.spiral_silk_m;
        buf[5] = r.nodes as f64;
        *std::ptr::addr_of_mut!(LEN) = 6;
    }
    6.0
}

/// One classification cell: known source kind (UI ids) + variant 0..2 on a
/// fresh web. Writes [true_id, pred_id, confidence, peak_hz, centroid_hz,
/// burstiness, rms_uN, low_frac, high_frac] into the buffer head.
#[no_mangle]
pub extern "C" fn web_classify_cell(kind: f64, variant: f64) -> f64 {
    let p = sim().p.clone();
    let kind_id = (kind as u8).min(5);
    let c = crate::classify_cell(&p, kind_id, variant as usize);
    unsafe {
        let buf = &mut *std::ptr::addr_of_mut!(BUFFER);
        buf[0] = kind_id as f64;
        buf[1] = c.kind_id as f64;
        buf[2] = c.confidence;
        buf[3] = c.features.peak_hz;
        buf[4] = c.features.centroid_hz;
        buf[5] = c.features.burstiness;
        buf[6] = c.features.rms_un;
        buf[7] = c.features.low_frac;
        buf[8] = c.features.high_frac;
        *std::ptr::addr_of_mut!(LEN) = 9;
    }
    9.0
}
