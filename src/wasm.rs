//! Hand-written WASM exports: zero imports, no wasm-bindgen.
//!
//! The page keeps one live simulation here and runs experiments in worker
//! threads, each with its own instance of this module. Data crosses through
//! two buffers: the per-frame state (`web_frame`) and a scratch area
//! (`web_scratch`) for everything else.

use crate::*;
use std::ptr::{addr_of, addr_of_mut};

const SCRATCH_LEN: usize = 16384;
/// Doubles per serialised template: theta, r / R, 16 pattern values.
const TEMPLATE_LEN: usize = 18;
/// Frame header length; node positions start here.
const HEADER: usize = 80;
/// Samples per leg returned by `web_traces`.
const TRACE_LEN: usize = 512;

static mut SIM: Option<Sim> = None;
static mut FRAME: Vec<f64> = Vec::new();
static mut SCRATCH: [f64; SCRATCH_LEN] = [0.0; SCRATCH_LEN];

// SAFETY for the three accessors: a WASM instance is single-threaded and no
// export calls another, so at most one of each reference is live at a time.
fn sim() -> &'static mut Sim {
    unsafe { (*addr_of_mut!(SIM)).get_or_insert_with(|| Sim::new(Params::default())) }
}
fn scratch() -> &'static mut [f64; SCRATCH_LEN] {
    unsafe { &mut *addr_of_mut!(SCRATCH) }
}
fn frame() -> &'static mut Vec<f64> {
    unsafe { &mut *addr_of_mut!(FRAME) }
}

#[no_mangle]
pub extern "C" fn web_scratch() -> *const f64 {
    addr_of!(SCRATCH) as *const f64
}

/// Initialise / rebuild the web. The template library, estimator mode and
/// hunt score survive. Returns the node count.
#[no_mangle]
pub extern "C" fn web_init(
    radials: f64,
    rings: f64,
    radius_mm: f64,
    tension_un: f64,
    e_gpa: f64,
    zeta_spiral: f64,
    humidity: f64,
    spider_mg: f64,
    free_sector: f64,
    gravity: f64,
    signal_thread: f64,
    failure: f64,
    glue: f64,
) -> f64 {
    let p = Params {
        radials: (radials as usize).clamp(8, 48),
        rings: (rings as usize).clamp(8, 26),
        radius: (radius_mm / 1000.0).clamp(0.05, 0.45),
        radial_tension: (tension_un * 1e-6).clamp(2e-5, 3e-3),
        radial_e: (e_gpa * 1e9).clamp(5e8, 2e10),
        zeta_spiral: zeta_spiral.clamp(0.01, 1.2),
        humidity: humidity.clamp(0.0, 1.0),
        spider_mass: (spider_mg * 1e-6).clamp(1e-5, 3e-3),
        free_sector: free_sector > 0.5,
        gravity: gravity > 0.5,
        signal_thread: signal_thread > 0.5,
        failure: failure > 0.5,
        glue: glue > 0.5,
        ..Params::default()
    };
    let mut s = Sim::new(p);
    if let Some(old) = unsafe { (*addr_of_mut!(SIM)).take() } {
        s.templates = old.templates;
        s.estimator_mode = old.estimator_mode;
        s.hunt.attempts = old.hunt.attempts;
        s.hunt.successes = old.hunt.successes;
    }
    let n = s.n;
    unsafe { *addr_of_mut!(SIM) = Some(s) };
    n as f64
}

/// kind: 0 none, 1 prey, 2 buzz, 3 mate, 4 wind, 5 rain, 6 pluck.
/// `settled` 1: the source has been hanging there for a while (its sag is
/// solved); 0: it arrives now and the web bounces.
/// The position is clamped to the capture area; read it back from the frame.
#[no_mangle]
pub extern "C" fn web_set_source(
    kind: f64,
    x_mm: f64,
    y_mm: f64,
    mass_mg: f64,
    freq: f64,
    force_mn: f64,
    impact_v: f64,
    settled: f64,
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
    let src = Source {
        kind,
        x: x_mm / 1000.0,
        y: y_mm / 1000.0,
        mass: mass_mg * 1e-6,
        freq,
        force: force_mn * 1e-3,
        impact_v,
    };
    if settled > 0.5 {
        sim().set_source_settled(src);
    } else {
        sim().set_source(src);
    }
}

/// Restore all threads and the resting shape; the source stays attached.
#[no_mangle]
pub extern "C" fn web_reset() {
    sim().reset();
}

/// Cut the radial nearest this direction. Returns its index.
#[no_mangle]
pub extern "C" fn web_cut(angle_deg: f64) -> f64 {
    sim().cut_radial(angle_deg.to_radians()) as f64
}

/// Advance physics by `ms` milliseconds of simulated time.
#[no_mangle]
pub extern "C" fn web_step(ms: f64) {
    sim().advance_sampled((ms / 1000.0).clamp(0.0, 0.05));
}

#[no_mangle]
pub extern "C" fn web_set_estimator(mode: f64) {
    sim().estimator_mode = (mode as u8).min(2);
}

/// Web topology into scratch: per spring a, b, kind (0 radial, 1 spiral),
/// tension at rest [N]. Returns the spring count.
#[no_mangle]
pub extern "C" fn web_topology() -> f64 {
    let s = sim();
    for (sp, out) in s.springs.iter().zip(scratch().chunks_exact_mut(4)) {
        out[0] = sp.a as f64;
        out[1] = sp.b as f64;
        out[2] = if sp.kind == SpringKind::Radial { 0.0 } else { 1.0 };
        out[3] = sp.elastic_tension(sp.rest * (1.0 + sp.base_strain));
    }
    s.springs.len() as f64
}

/// Current state; returns a pointer to web_frame_len() doubles.
///
/// 0 time s, 1 nodes, 2 springs, 3 estimate theta, 4 estimate r m,
/// 5 confidence, 6 transverse contrast, 7 max |z| m, 8 c_transverse,
/// 9 c_longitudinal, 10 library size, 11 capture radius m, 12 slack radial
/// segments, 13 energy J, 14..22 leg longitudinal RMS N, 22..30 leg
/// transverse RMS m, 30..38 sensor angles, 38 radius of the sensed ring m,
/// 39 dt s, 46..50 theta_long, conf_long, theta_trans, conf_trans,
/// 50 spider x, 51 spider y, 52 broken threads, 53 escape progress,
/// 54 escaped, 55 signal-thread mode, 56 hunt state, 57 x, 58 y,
/// 59 heading, 60 target theta, 61 target r, 62 outcome, 63 attempts,
/// 64 successes, 65 class id, 66 class score, 67 peak Hz, 68 centroid Hz,
/// 69 burstiness, 70 low-frequency share, 71 hunt confidence, 72 source x,
/// 73 source y, 74 source kind; then x, y, z per node [m] from 80; then
/// tension [N] (-1 when broken) per spring.
#[no_mangle]
pub extern "C" fn web_frame() -> *const f64 {
    let s = sim();
    let out = frame();
    out.clear();
    out.resize(HEADER, 0.0);
    let (theta, r, conf, contrast) = s.estimate();
    out[0] = s.time;
    out[1] = s.n as f64;
    out[2] = s.springs.len() as f64;
    out[3..7].copy_from_slice(&[theta, r, conf, contrast]);
    out[7] = s.max_z();
    out[8] = s.p.c_transverse();
    out[9] = s.p.c_longitudinal();
    out[10] = s.templates.len() as f64;
    out[11] = s.p.radius;
    out[12] = s.slack_radials() as f64;
    out[13] = s.energy();
    for leg in 0..8 {
        out[14 + leg] = s.env_long[leg].sqrt();
        out[22 + leg] = s.env_trans[leg].sqrt();
        out[30 + leg] = s.sensor_angle[leg];
    }
    out[38] = s.p.ring_radius(s.p.sensor_ring());
    out[39] = s.dt;
    let (th_l, conf_l, th_t, conf_t, _) = s.cues();
    out[46..50].copy_from_slice(&[th_l, conf_l, th_t, conf_t]);
    out[50] = s.pos[s.spider_node][0];
    out[51] = s.pos[s.spider_node][1];
    out[52] = s.broken_count as f64;
    out[53] = s.escape_progress;
    out[54] = s.escaped as u8 as f64;
    out[55] = s.p.signal_thread as u8 as f64;
    let h = &s.hunt;
    out[56..65].copy_from_slice(&[
        h.state as f64, h.x, h.y, h.heading, h.target_theta, h.target_r,
        h.outcome as f64, h.attempts as f64, h.successes as f64,
    ]);
    out[71] = h.conf;
    let c = s.classify();
    out[65..71].copy_from_slice(&[
        c.kind_id as f64, c.confidence, c.features.peak_hz,
        c.features.centroid_hz, c.features.burstiness, c.features.low_frac,
    ]);
    out[72] = s.source.x;
    out[73] = s.source.y;
    out[74] = match s.source.kind {
        SourceKind::None => 0.0,
        SourceKind::Prey => 1.0,
        SourceKind::Buzz => 2.0,
        SourceKind::Mate => 3.0,
        SourceKind::Wind => 4.0,
        SourceKind::Rain => 5.0,
        SourceKind::Pluck => 6.0,
    };
    out.extend(s.pos.iter().flatten());
    out.extend(s.springs.iter().map(|sp| if sp.alive { sp.tension } else { -1.0 }));
    out.as_ptr()
}

#[no_mangle]
pub extern "C" fn web_frame_len() -> f64 {
    frame().len() as f64
}

/// Spectrum of the strongest leg into scratch: band frequency [Hz],
/// transverse amplitude [um], delta-tension amplitude [uN]. Returns the
/// band count.
#[no_mangle]
pub extern "C" fn web_spectrum() -> f64 {
    let (trans, long) = sim().strongest_leg_signal();
    let buf = scratch();
    let t = band_spectrum(&amplitude_spectrum(&trans));
    let l = band_spectrum(&amplitude_spectrum(&long));
    for b in 0..BANDS {
        buf[b] = band_freq(b);
        buf[BANDS + b] = t[b];
        buf[2 * BANDS + b] = l[b];
    }
    BANDS as f64
}

/// Recent history of every leg into scratch: 8 x 512 transverse [um], then
/// 8 x 512 delta-tension [uN], 1 kHz, oldest first, zero-padded at the
/// front. Returns the number of valid samples per leg.
#[no_mangle]
pub extern "C" fn web_traces() -> f64 {
    sim().copy_history(TRACE_LEN, scratch()) as f64
}

// ------------------------------------------------- template library

fn write_template(t: &Template, out: &mut [f64]) {
    out[0] = t.theta;
    out[1] = t.r;
    out[2..TEMPLATE_LEN].copy_from_slice(&t.pattern);
}

/// Library positions into scratch as (r / R, theta deg). Returns the count.
#[no_mangle]
pub extern "C" fn web_library_grid() -> f64 {
    let grid = template_grid();
    for (&(rf, theta), out) in grid.iter().zip(scratch().chunks_exact_mut(2)) {
        out[0] = rf;
        out[1] = theta.to_degrees();
    }
    grid.len() as f64
}

/// Current library into scratch, 18 doubles per template. Returns the count.
#[no_mangle]
pub extern "C" fn web_library_get() -> f64 {
    let s = sim();
    for (t, out) in s.templates.iter().zip(scratch().chunks_exact_mut(TEMPLATE_LEN)) {
        write_template(t, out);
    }
    s.templates.len() as f64
}

/// Replace the library with `count` templates read from scratch.
#[no_mangle]
pub extern "C" fn web_library_set(count: f64) {
    sim().templates = scratch()
        .chunks_exact(TEMPLATE_LEN)
        .take(count as usize)
        .map(|c| {
            let mut pattern = [0.0; 16];
            pattern.copy_from_slice(&c[2..]);
            Template { theta: c[0], r: c[1], pattern }
        })
        .collect();
}

/// Restore the library shipped for the default web.
#[no_mangle]
pub extern "C" fn web_library_default() {
    sim().templates = default_templates();
}

// ------------------------------- experiment cells (run in workers)

/// Measure one library template on a fresh web like the current one.
#[no_mangle]
pub extern "C" fn web_template_cell(r_frac: f64, theta_deg: f64) -> f64 {
    let p = &sim().p;
    let t = template_cell(p, r_frac * p.radius, theta_deg.to_radians());
    write_template(&t, scratch());
    TEMPLATE_LEN as f64
}

/// Localise a standard prey on a fresh web, using the current library and
/// estimator mode: direction error [deg], distance error [mm], estimated
/// theta [rad] and r [m].
#[no_mangle]
pub extern "C" fn web_sweep_cell(r_frac: f64, theta_deg: f64) -> f64 {
    let s = sim();
    let lib = [Library { templates: s.templates.clone(), mode: s.estimator_mode }];
    let l = localize_test(&s.p, &lib, r_frac * s.p.radius, theta_deg.to_radians())[0];
    scratch()[..4].copy_from_slice(&[l.dir_err_deg, l.dist_err_m * 1e3, l.theta, l.r]);
    4.0
}

/// Score one geometry: median and mean direction error [deg], total, radial
/// and spiral silk [m].
#[no_mangle]
pub extern "C" fn web_geometry_cell(radials: f64, rings: f64, free_sector: f64) -> f64 {
    let r = geometry_cell(
        &sim().p,
        (radials as usize).clamp(8, 48),
        (rings as usize).clamp(8, 26),
        free_sector > 0.5,
    );
    scratch()[..5].copy_from_slice(&[
        r.median_dir_err_deg, r.mean_dir_err_deg, r.silk_m, r.radial_silk_m, r.spiral_silk_m,
    ]);
    5.0
}

/// Classify a known source: predicted id, rule score.
#[no_mangle]
pub extern "C" fn web_classify_cell(kind: f64, variant: f64) -> f64 {
    let c = classify_cell(&sim().p, (kind as u8).min(5), variant as usize);
    scratch()[..2].copy_from_slice(&[c.kind_id as f64, c.confidence]);
    2.0
}

/// Start the turn-and-run hunt (decisions from estimate() only, D15).
/// Returns 1 if started, 0 if there is no body to hunt.
#[no_mangle]
pub extern "C" fn web_hunt_start() -> f64 {
    sim().start_hunt() as u8 as f64
}
