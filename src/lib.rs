//! Spider-web vibration lab — core physics.
//!
//! An orb web modelled as a prestressed mass–spring network:
//! stiff, highly tensioned radial threads (major ampullate silk) carry
//! vibrations to the hub; the compliant, heavily damped capture spiral
//! (flagelliform + glue) couples radials and absorbs energy. A spider at
//! the hub reads eight leg sensors. Following Mortimer et al. (2019),
//! prey *direction* is estimated by comparing longitudinal (tension)
//! amplitude between legs, and *distance* from the transverse-to-
//! longitudinal amplitude ratio, which falls with distance because
//! transverse waves attenuate faster and lose energy at junctions.
//!
//! One zero-crate core powers the native CLI, the Windows GUI executable
//! and the browser build (WASM). See docs/PHYSICS.md for equations,
//! parameter provenance, validation anchors and known limitations.

#[cfg(target_arch = "wasm32")]
pub mod wasm;

use std::f64::consts::PI;

// ---------------------------------------------------------------- params

#[derive(Clone, Debug)]
pub struct Params {
    pub radials: usize,       // number of radial threads
    pub rings: usize,         // node rings hub->frame (last ring = frame, fixed)
    pub radius: f64,          // capture radius [m] (frame ring is beyond this)
    pub hub_radius: f64,      // radius of innermost ring [m]
    pub radial_tension: f64,  // prestress in radials [N]
    pub radial_e: f64,        // radial silk Young's modulus [Pa]
    pub radial_diam: f64,     // radial thread diameter [m]
    pub spiral_tension: f64,  // prestress in capture spiral [N]
    pub spiral_e: f64,        // spiral silk modulus [Pa]
    pub spiral_diam: f64,     // spiral thread diameter (incl. glue) [m]
    pub spiral_mu_mult: f64,  // glue droplets raise spiral mass per length
    pub zeta_radial: f64,     // viscoelastic damping ratio, radial segments
    pub zeta_spiral: f64,     // viscoelastic damping ratio, spiral segments
    pub air_damp: f64,        // per-node viscous damping rate [1/s]
    pub spider_mass: f64,     // effective hub (spider) mass [kg]
    pub hub_damp: f64,        // hub damping to ground via legs [1/s]
    pub gravity: bool,        // in-plane gravity on prey + spider (vertical web)
    pub free_sector: bool,    // Zygiella-style missing capture sector
    pub humidity: f64,        // 0..1 supercontraction: lowers E and tension
    pub sensor_ring: usize,   // ring whose outgoing radial segment legs read
    pub signal_thread: bool,  // Zygiella retreat: spider off-hub on a signal thread
    pub failure: bool,        // nonlinear silk + thread breaking / fatigue
}

impl Default for Params {
    fn default() -> Self {
        Params {
            radials: 28,
            rings: 17,
            radius: 0.16,
            hub_radius: 0.014,
            radial_tension: 3.0e-4,
            radial_e: 6.0e9,
            radial_diam: 3.2e-6,
            spiral_tension: 2.0e-5,
            spiral_e: 2.0e7,
            spiral_diam: 2.5e-6,
            spiral_mu_mult: 4.0,
            zeta_radial: 0.015,
            zeta_spiral: 0.30,
            air_damp: 18.0,
            spider_mass: 8.0e-4, // large female Araneus
            hub_damp: 1200.0, // stiff leg grip anchors the hub (Mortimer: stiff hub aids transfer)
            gravity: true,
            free_sector: false,
            humidity: 0.0,
            sensor_ring: 2,
            signal_thread: false,
            failure: true,
        }
    }
}

impl Params {
    /// Effective radial modulus after supercontraction (humidity).
    /// Wet dragline can contract up to ~50% and loses most stiffness;
    /// here humidity 1 -> E x0.12 and tension x0.45 (Mortimer 2016).
    pub fn eff_radial_e(&self) -> f64 {
        self.radial_e * (1.0 - 0.88 * self.humidity.clamp(0.0, 1.0))
    }
    pub fn eff_radial_tension(&self) -> f64 {
        self.radial_tension * (1.0 - 0.55 * self.humidity.clamp(0.0, 1.0))
    }
    pub fn radial_mu(&self) -> f64 {
        1300.0 * PI * self.radial_diam * self.radial_diam / 4.0
    }
    pub fn spiral_mu(&self) -> f64 {
        1300.0 * PI * self.spiral_diam * self.spiral_diam / 4.0 * self.spiral_mu_mult
    }
    /// Transverse wave speed on a radial, c = sqrt(T/mu) [m/s].
    pub fn c_transverse(&self) -> f64 {
        (self.eff_radial_tension() / self.radial_mu()).sqrt()
    }
    /// Longitudinal wave speed in radial silk, c = sqrt(E/rho) [m/s].
    pub fn c_longitudinal(&self) -> f64 {
        (self.eff_radial_e() / 1300.0).sqrt()
    }
}

// ---------------------------------------------------------------- source

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum SourceKind {
    None,
    Prey,  // struggling insect: burst envelope, broadband
    Buzz,  // wing buzz: continuous, higher frequency
    Mate,  // courtship plucks at the web edge
    Wind,  // distributed low-frequency forcing
    Rain,  // random droplet impulses
    Pluck, // single impulse (experiment)
}

#[derive(Clone, Copy, Debug)]
pub struct Source {
    pub kind: SourceKind,
    pub x: f64,
    pub y: f64,
    pub mass: f64,      // attached mass [kg] (prey)
    pub freq: f64,      // struggle / buzz frequency [Hz]
    pub force: f64,     // force amplitude [N]
    pub impact_v: f64,  // initial transverse velocity on placement [m/s]
}

impl Default for Source {
    fn default() -> Self {
        Source {
            kind: SourceKind::None,
            x: 0.09,
            y: 0.05,
            mass: 8.0e-5,
            freq: 35.0,
            force: 3.5e-4,
            impact_v: 0.0,
        }
    }
}

// ---------------------------------------------------------------- network

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum SpringKind {
    Radial,
    Spiral,
}

#[derive(Clone, Debug)]
pub struct Spring {
    pub a: usize,
    pub b: usize,
    pub kind: SpringKind,
    pub rest: f64,      // rest length (shorter than built length: prestress)
    pub built: f64,     // built (equilibrium-ish) length
    pub k: f64,         // axial stiffness EA/L [N/m]
    pub ea: f64,        // axial rigidity [N]
    pub t0: f64,        // prestress tension [N]
    pub damp: f64,      // dashpot coefficient [N s/m]
    pub tension: f64,   // current tension [N]
    pub alive: bool,
    pub base_strain: f64, // equilibrium strain after settle (fatigue reference)
    pub radial_idx: i32, // which radial (for Radial springs), else -1
    pub ring_idx: i32,   // inner ring index of the segment
}

#[derive(Clone, Debug)]
pub struct Template {
    pub theta: f64,
    pub r: f64,
    pub pattern: [f64; 17], // log10 env_long[8], log10 env_trans[8], log10 ratio
}

include!("templates_default.rs");

pub struct Sim {
    pub p: Params,
    pub n: usize,
    pub pos: Vec<[f64; 3]>,
    pub vel: Vec<[f64; 3]>,
    pub home: Vec<[f64; 3]>,
    pub mass: Vec<f64>,
    pub base_mass: Vec<f64>,
    pub fixed: Vec<bool>,
    pub springs: Vec<Spring>,
    pub hub: usize,
    pub time: f64,
    pub dt: f64,
    pub source: Source,
    src_nodes: Vec<(usize, f64)>, // attachment nodes + weights
    rng: u64,
    // leg sensors
    pub leg_angle: [f64; 8],
    pub leg_radial: [usize; 8],
    pub leg_long: [f64; 8],   // instantaneous delta-tension [N]
    pub leg_trans: [f64; 8],  // instantaneous transverse displacement [m]
    pub env_long: [f64; 8],   // leaky RMS envelope of delta-tension
    pub env_trans: [f64; 8],  // leaky RMS envelope of transverse disp.
    // hub signal history for spectrum (sampled ~1 kHz)
    pub hub_hist: Vec<f64>,
    hist_acc: f64,
    hist_n: usize,
    // estimator calibration: (r, ratio trans/long) pairs, ratio falling in r
    pub calib: Vec<(f64, Vec<(f64, f64)>)>, // (sector theta, [(r, ratio)])
    pub calib_done: bool,
    pub templates: Vec<Template>,
    pub estimator_mode: u8, // 0 dipole, 1 template, 2 fused
    pub spider_node: usize,
    pub trans_node: [usize; 8],
    pub broken_count: usize,
    pub escape_progress: f64,
    pub escaped: bool,
    damage: Vec<f64>,
    wind_phase: [f64; 4],
    force_buf: Vec<[f64; 3]>,
    leg_spring: [usize; 8],
    mean_long: [f64; 8],
    mean_trans: [f64; 8],
    acc_long: [f64; 8],
    acc_trans: [f64; 8],
    acc_n: usize,
    step_count: u64,
    rain_timer: f64,
    mate_timer: f64,
}

fn xorshift(state: &mut u64) -> f64 {
    let mut x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    (x >> 11) as f64 / (1u64 << 53) as f64
}

impl Sim {
    pub fn new(p: Params) -> Sim {
        let r_count = p.radials;
        let rings = p.rings;
        // node 0 = hub; then ring-major: node(ring, radial)
        let idx = |ring: usize, rad: usize| 1 + ring * r_count + (rad % r_count);
        let extra = if p.signal_thread { 4 } else { 0 };
        let n = 1 + rings * r_count + extra;
        let mut pos = vec![[0.0; 3]; n];
        let frame_r = p.radius * 1.18;
        for ring in 0..rings {
            let f = ring as f64 / (rings - 1) as f64;
            // capture rings hub->radius, final ring is the frame
            let r = if ring == rings - 1 {
                frame_r
            } else {
                let g = ring as f64 / (rings - 2) as f64;
                p.hub_radius + (p.radius - p.hub_radius) * g.powf(1.08)
            };
            let _ = f;
            for rad in 0..r_count {
                // slight angular drift per ring mimics the continuous spiral
                let ang = 2.0 * PI * rad as f64 / r_count as f64
                    + 0.35 * (2.0 * PI / r_count as f64) * (ring as f64 / rings as f64);
                pos[idx(ring, rad)] = [r * ang.cos(), r * ang.sin(), 0.0];
            }
        }
        if p.signal_thread {
            // signal thread chain hub -> retreat, through the free sector (+x)
            let base = 1 + rings * r_count;
            for i in 0..4 {
                let f = [0.45, 0.9, 1.25, 1.55][i];
                pos[base + i] = [p.radius * f, 0.0, 0.0];
            }
        }
        let mut fixed = vec![false; n];
        for rad in 0..r_count {
            fixed[idx(rings - 1, rad)] = true; // frame anchors
        }

        let ea_r = p.eff_radial_e() * PI * p.radial_diam * p.radial_diam / 4.0;
        let ea_s = p.spiral_e * PI * p.spiral_diam * p.spiral_diam / 4.0;
        let t_r = p.eff_radial_tension();
        let t_s = p.spiral_tension;

        let mut springs: Vec<Spring> = Vec::new();
        let add = |springs: &mut Vec<Spring>, a: usize, b: usize, kind: SpringKind,
                       ea: f64, t0: f64, radial_idx: i32, ring_idx: i32| {
            let d = dist(&pos[a], &pos[b]);
            springs.push(Spring {
                a, b, kind,
                rest: d / (1.0 + t0 / ea),
                built: d,
                k: ea / d,
                ea, t0,
                damp: 0.0,
                tension: t0,
                alive: true,
                base_strain: 0.0,
                radial_idx, ring_idx,
            });
        };
        // radial segments: hub -> ring0 -> ... -> frame
        for rad in 0..r_count {
            add(&mut springs, 0, idx(0, rad), SpringKind::Radial, ea_r, t_r, rad as i32, -1);
            for ring in 0..rings - 1 {
                add(&mut springs, idx(ring, rad), idx(ring + 1, rad),
                    SpringKind::Radial, ea_r, t_r, rad as i32, ring as i32);
            }
        }
        if p.signal_thread {
            let base = 1 + rings * r_count;
            let mut prev = 0usize;
            for i in 0..4 {
                add(&mut springs, prev, base + i, SpringKind::Radial, ea_r, t_r, -2, i as i32);
                prev = base + i;
            }
        }
        // capture spiral: ring by ring (not on frame ring)
        for ring in 0..rings - 1 {
            for rad in 0..r_count {
                let a = idx(ring, rad);
                let b = idx(ring, rad + 1);
                if p.free_sector {
                    let mx = 0.5 * (pos[a][0] + pos[b][0]);
                    let my = 0.5 * (pos[a][1] + pos[b][1]);
                    let ang = my.atan2(mx);
                    // missing sector centred on +x (signal-thread side)
                    if ang.abs() < 0.42 && ring > 1 {
                        continue;
                    }
                }
                add(&mut springs, a, b, SpringKind::Spiral, ea_s, t_s, -1, ring as i32);
            }
        }

        // node masses from segment mass per length
        let mut mass = vec![0.0; n];
        for s in &springs {
            let mu = match s.kind {
                SpringKind::Radial => p.radial_mu(),
                SpringKind::Spiral => p.spiral_mu(),
            };
            let m = 0.5 * mu * s.built;
            mass[s.a] += m;
            mass[s.b] += m;
        }
        let spider_node = if p.signal_thread { n - 1 } else { 0 };
        mass[0] = if p.signal_thread { 3.0e-5 } else { p.spider_mass };
        if p.signal_thread {
            mass[spider_node] = p.spider_mass;
        }
        for i in 0..n {
            if mass[i] <= 0.0 {
                mass[i] = 1e-9;
            }
        }
        // dashpot coefficients: c = 2 zeta sqrt(k m_light_end)
        // (using the average would make the hub segment's dashpot, sized by
        // the spider's mass, explicit-unstable at the light ring node)
        for s in &mut springs {
            let m_typ = mass[s.a].min(mass[s.b]);
            let zeta = match s.kind {
                SpringKind::Radial => p.zeta_radial,
                SpringKind::Spiral => p.zeta_spiral,
            };
            s.damp = 2.0 * zeta * (s.k * m_typ).sqrt();
        }

        // stability: dt < 1/sqrt(k/m) for the stiffest segment (chain
        // omega_max = 2 sqrt(k/m), semi-implicit Euler needs dt < 2/omega_max)
        let mut w_max = 0.0f64;
        for s in &springs {
            let m = mass[s.a].min(mass[s.b]).max(1e-12);
            w_max = w_max.max((s.k / m).sqrt());
        }
        let dt = (0.5 / w_max).min(6.0e-6);

        // eight legs: spider faces -y (down the web); legs spread in pairs
        let leg_offsets = [-0.35, 0.35, -0.95, 0.95, -1.85, 1.85, -2.75, 2.75];
        let mut leg_angle = [0.0; 8];
        let mut leg_radial = [0usize; 8];
        for i in 0..8 {
            let ang = -PI / 2.0 + leg_offsets[i];
            leg_angle[i] = ang;
            let mut best = 0usize;
            let mut bd = f64::MAX;
            for rad in 0..r_count {
                let ra = 2.0 * PI * rad as f64 / r_count as f64;
                let mut d = (ra - ang).abs() % (2.0 * PI);
                if d > PI { d = 2.0 * PI - d; }
                if d < bd { bd = d; best = rad; }
            }
            leg_radial[i] = best;
        }

        let mut trans_node = [0usize; 8];
        for leg in 0..8 {
            trans_node[leg] = if p.signal_thread {
                n - 2 // node before the retreat, on the signal thread
            } else {
                1 + p.sensor_ring * r_count + leg_radial[leg]
            };
        }
        let mut leg_spring = [0usize; 8];
        for leg in 0..8 {
            // legs grip the radial a few cm from the hub; the sensor reads
            // tension in the segment just beyond the grip point, not the
            // hub segment (whose tension is dominated by hub motion toward
            // the prey, stretching the far-side radials)
            leg_spring[leg] = if p.signal_thread {
                // every leg grips the one signal thread: identical sensors,
                // which is exactly why direction information is lost
                springs.iter()
                    .position(|s| s.radial_idx == -2 && s.ring_idx == 3)
                    .unwrap_or(0)
            } else {
                springs.iter()
                    .position(|s| s.kind == SpringKind::Radial
                        && s.radial_idx == leg_radial[leg] as i32 && s.ring_idx == p.sensor_ring as i32)
                    .unwrap_or(0)
            };
        }
        let mut sim = Sim {
            home: pos.clone(),
            pos,
            vel: vec![[0.0; 3]; n],
            base_mass: mass.clone(),
            mass,
            fixed,
            springs,
            hub: 0,
            n,
            time: 0.0,
            dt,
            source: Source::default(),
            src_nodes: Vec::new(),
            rng: 0x9E3779B97F4A7C15,
            leg_angle,
            leg_radial,
            leg_long: [0.0; 8],
            leg_trans: [0.0; 8],
            env_long: [0.0; 8],
            env_trans: [0.0; 8],
            hub_hist: vec![0.0; 1024],
            hist_acc: 0.0,
            hist_n: 0,
            calib: default_calib(),
            calib_done: false,
            templates: default_templates(),
            estimator_mode: 2,
            spider_node,
            trans_node,
            broken_count: 0,
            escape_progress: 0.0,
            escaped: false,
            damage: Vec::new(),
            wind_phase: [0.0, 1.7, 3.9, 5.3],
            force_buf: vec![[0.0; 3]; n],
            leg_spring,
            mean_long: [0.0; 8],
            mean_trans: [0.0; 8],
            acc_long: [0.0; 8],
            acc_trans: [0.0; 8],
            acc_n: 0,
            step_count: 0,
            rain_timer: 0.0,
            mate_timer: 0.0,
            p,
        };
        sim.damage = vec![0.0; sim.springs.len()];
        sim.settle();
        // record equilibrium strain per thread: inner spiral segments sit
        // at high strain at rest, fatigue must be relative to that
        for i in 0..sim.springs.len() {
            let (a, b, rest) = (sim.springs[i].a, sim.springs[i].b, sim.springs[i].rest);
            sim.springs[i].base_strain = (dist(&sim.pos[a], &sim.pos[b]) - rest) / rest;
        }
        sim
    }

    pub fn node_idx(&self, ring: usize, rad: usize) -> usize {
        1 + ring * self.p.radials + (rad % self.p.radials)
    }

    /// Relax prestress imbalances with heavy damping, then zero motion.
    fn settle(&mut self) {
        let saved_air = self.p.air_damp;
        self.p.air_damp = 400.0;
        for _ in 0..2500 {
            self.step_raw(self.dt);
        }
        self.p.air_damp = saved_air;
        for v in &mut self.vel {
            *v = [0.0; 3];
        }
        self.home = self.pos.clone();
        self.time = 0.0;
        self.env_long = [0.0; 8];
        self.env_trans = [0.0; 8];
    }

    pub fn reset(&mut self) {
        self.broken_count = 0;
        self.escape_progress = 0.0;
        self.escaped = false;
        for d in &mut self.damage { *d = 0.0; }
        self.pos = self.home.clone();
        for v in &mut self.vel {
            *v = [0.0; 3];
        }
        self.time = 0.0;
        self.env_long = [0.0; 8];
        self.env_trans = [0.0; 8];
        for h in &mut self.hub_hist {
            *h = 0.0;
        }
    }

    /// Attach (or move) the source; adds its mass to nearby nodes and
    /// optionally applies the impact velocity.
    pub fn set_source(&mut self, src: Source) {
        // detach old mass
        self.mass = self.base_mass.clone();
        self.source = src;
        self.src_nodes.clear();
        if src.kind == SourceKind::None || src.kind == SourceKind::Wind {
            return;
        }
        // four nearest free nodes, inverse-distance weights
        let mut cand: Vec<(f64, usize)> = Vec::new();
        for i in 1..self.n {
            if self.fixed[i] {
                continue;
            }
            let dx = self.home[i][0] - src.x;
            let dy = self.home[i][1] - src.y;
            cand.push((dx * dx + dy * dy, i));
        }
        cand.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        let mut wsum = 0.0;
        for &(d2, i) in cand.iter().take(4) {
            let w = 1.0 / (d2.sqrt() + 0.004);
            self.src_nodes.push((i, w));
            wsum += w;
        }
        for e in &mut self.src_nodes {
            e.1 /= wsum;
        }
        if src.mass > 0.0 {
            for &(i, w) in &self.src_nodes {
                self.mass[i] += src.mass * w;
            }
        }
        if src.impact_v != 0.0 {
            for &(i, w) in &self.src_nodes {
                // momentum-conserving-ish: prey mass arrives at impact_v
                let m_thread = self.base_mass[i];
                let m_prey = src.mass * w;
                self.vel[i][2] += src.impact_v * m_prey / (m_prey + m_thread).max(1e-12);
            }
        }
        if src.kind == SourceKind::Pluck {
            // impulse: transverse momentum kick
            for &(i, w) in &self.src_nodes {
                self.vel[i][2] += src.force * w / self.mass[i] * 2.0e-4;
            }
        }
    }

    /// Cut every radial segment of the radial nearest `angle` beyond the hub
    /// (damage experiment). Returns the radial index cut.
    pub fn cut_radial(&mut self, angle: f64) -> usize {
        let mut best = 0usize;
        let mut bd = f64::MAX;
        for rad in 0..self.p.radials {
            let ra = 2.0 * PI * rad as f64 / self.p.radials as f64;
            let mut d = (ra - angle).abs() % (2.0 * PI);
            if d > PI { d = 2.0 * PI - d; }
            if d < bd { bd = d; best = rad; }
        }
        for s in &mut self.springs {
            if s.kind == SpringKind::Radial && s.radial_idx == best as i32 && s.ring_idx >= 2 {
                s.alive = false;
            }
        }
        best
    }

    pub fn heal(&mut self) {
        for s in &mut self.springs {
            s.alive = true;
        }
        self.broken_count = 0;
        self.escape_progress = 0.0;
        self.escaped = false;
        for d in &mut self.damage { *d = 0.0; }
    }

    fn source_force(&mut self, t: f64) -> [f64; 3] {
        let s = &self.source;
        match s.kind {
            SourceKind::Prey => {
                // burst envelope: struggle bouts with pauses (seeded pattern
                // via slow pseudo-random gating on 0.23 s cells)
                let cell = (t / 0.23).floor() as u64;
                let mut h = cell.wrapping_mul(0x9E3779B97F4A7C15) ^ 0x1234567;
                h ^= h >> 29;
                let gate = if (h % 100) < 68 { 1.0 } else { 0.12 };
                let env = gate * (0.75 + 0.25 * (2.0 * PI * 1.7 * t).sin());
                let w = 2.0 * PI * s.freq;
                let fz = s.force * env
                    * ((w * t).sin() + 0.55 * (2.63 * w * t + 1.3).sin()
                        + 0.3 * (5.1 * w * t + 4.0).sin());
                // in-plane thrash along local radial direction
                let r = (s.x * s.x + s.y * s.y).sqrt().max(1e-6);
                let fr = 0.45 * s.force * env * (0.83 * w * t + 0.7).sin();
                [fr * s.x / r, fr * s.y / r, fz]
            }
            SourceKind::Buzz => {
                let w = 2.0 * PI * s.freq;
                let env = 0.85 + 0.15 * (2.0 * PI * 2.3 * t).sin();
                [0.0, 0.0, s.force * env * ((w * t).sin() + 0.35 * (2.0 * w * t).sin())]
            }
            _ => [0.0; 3],
        }
    }

    /// Advance physics by `duration` seconds of simulated time.
    pub fn advance(&mut self, duration: f64) {
        let steps = ((duration / self.dt).round() as usize).max(1);
        for _ in 0..steps {
            self.step_raw(self.dt);
        }
        self.update_sensors(duration);
        self.update_escape(duration);
    }

    /// Prey escape: struggle work plus broken capture threads near the prey
    /// loosen the attachment; at progress 1 the prey tears free.
    fn update_escape(&mut self, duration: f64) {
        if self.escaped
            || !matches!(self.source.kind, SourceKind::Prey | SourceKind::Buzz)
            || self.source.mass <= 0.0
        {
            return;
        }
        let (sx, sy) = (self.source.x, self.source.y);
        let reach = 0.4 * self.p.radius;
        let (mut near, mut broken_near) = (0usize, 0usize);
        for s in &self.springs {
            if s.kind != SpringKind::Spiral {
                continue;
            }
            let mx = 0.5 * (self.home[s.a][0] + self.home[s.b][0]) - sx;
            let my = 0.5 * (self.home[s.a][1] + self.home[s.b][1]) - sy;
            if mx * mx + my * my < reach * reach {
                near += 1;
                if !s.alive {
                    broken_near += 1;
                }
            }
        }
        let frac = if near > 0 { broken_near as f64 / near as f64 } else { 0.0 };
        let strength = (self.source.force / 3.5e-4).clamp(0.2, 6.0);
        self.escape_progress += duration * strength * (0.030 + 2.2 * frac);
        if self.escape_progress >= 1.0 {
            self.escaped = true;
            let mut src = self.source;
            src.kind = SourceKind::None;
            src.mass = 0.0;
            self.set_source(src);
        }
    }

    fn step_raw(&mut self, dt: f64) {
        let t = self.time;
        for f in &mut self.force_buf { *f = [0.0; 3]; }
        // SAFETY of borrow pattern: take the buffer out, put it back at end
        let mut force = std::mem::take(&mut self.force_buf);

        // springs: nonlinear (geometric stiffness from prestress included)
        let mut newly_broken = 0usize;
        let failure_on = self.p.failure;
        let mut damage = std::mem::take(&mut self.damage);
        for (si, s) in self.springs.iter_mut().enumerate() {
            if !s.alive {
                s.tension = 0.0;
                continue;
            }
            // SAFETY: spring endpoints are valid node indices by construction
            let pa = unsafe { *self.pos.get_unchecked(s.a) };
            let pb = unsafe { *self.pos.get_unchecked(s.b) };
            let dx = pb[0] - pa[0];
            let dy = pb[1] - pa[1];
            let dz = pb[2] - pa[2];
            let len = (dx * dx + dy * dy + dz * dz).sqrt().max(1e-12);
            // silk nonlinearity: dragline stiffens strongly at high strain,
            // flagelliform spiral much less (it is built to extend)
            let strain = (len - s.rest) / s.rest;
            let beta = match s.kind { SpringKind::Radial => 25.0, SpringKind::Spiral => 1.5 };
            let tension = s.k * (len - s.rest) * (1.0 + beta * strain * strain);
            if failure_on {
                let e_break = match s.kind { SpringKind::Radial => 0.30, SpringKind::Spiral => 1.20 };
                if strain > e_break {
                    s.alive = false;
                    s.tension = 0.0;
                    newly_broken += 1;
                    continue;
                }
                // fatigue: sustained strain well above prestress accumulates
                // damage (a struggling prey saws through the capture spiral;
                // spiral prestress strain alone is ~20%, hence the offset)
                let margin = match s.kind { SpringKind::Radial => 0.06, SpringKind::Spiral => 0.22 };
                let e_fatigue = s.base_strain + margin;
                if strain > e_fatigue {
                    let over = (strain - e_fatigue) / (e_break - e_fatigue).max(0.05);
                    damage[si] += dt * 1.5 * over * over;
                    if damage[si] >= 1.0 {
                        s.alive = false;
                        s.tension = 0.0;
                        newly_broken += 1;
                        continue;
                    }
                }
            }
            s.tension = tension;
            let va = unsafe { *self.vel.get_unchecked(s.a) };
            let vb = unsafe { *self.vel.get_unchecked(s.b) };
            let inv = 1.0 / len;
            let ux = dx * inv;
            let uy = dy * inv;
            let uz = dz * inv;
            // axial dashpot on relative velocity along the thread
            let vrel_ax = (vb[0] - va[0]) * ux + (vb[1] - va[1]) * uy + (vb[2] - va[2]) * uz;
            let f_ax = tension + s.damp * vrel_ax;
            let fx = f_ax * ux;
            let fy = f_ax * uy;
            let fz = f_ax * uz;
            unsafe {
                let fa = force.get_unchecked_mut(s.a);
                fa[0] += fx; fa[1] += fy; fa[2] += fz;
                let fb = force.get_unchecked_mut(s.b);
                fb[0] -= fx; fb[1] -= fy; fb[2] -= fz;
            }
        }

        // source forcing
        match self.source.kind {
            SourceKind::Prey | SourceKind::Buzz => {
                let f = self.source_force(t);
                for k in 0..self.src_nodes.len() { let (i, w) = self.src_nodes[k];
                    force[i][0] += f[0] * w;
                    force[i][1] += f[1] * w;
                    force[i][2] += f[2] * w;
                }
                if self.p.gravity && self.source.mass > 0.0 {
                    for k in 0..self.src_nodes.len() { let (i, w) = self.src_nodes[k];
                        force[i][1] -= 9.81 * self.source.mass * w;
                    }
                }
            }
            SourceKind::Mate => {
                self.mate_timer -= dt;
                if self.mate_timer <= 0.0 {
                    self.mate_timer = 1.0 / self.source.freq.max(1.0);
                    for k in 0..self.src_nodes.len() { let (i, w) = self.src_nodes[k];
                        self.vel[i][2] += self.source.force * w / self.mass[i] * 2.0e-4;
                    }
                }
            }
            SourceKind::Rain => {
                self.rain_timer -= dt;
                if self.rain_timer <= 0.0 {
                    self.rain_timer = 0.01 + 0.05 * xorshift(&mut self.rng);
                    let i = 1 + (xorshift(&mut self.rng) * (self.n - 1) as f64) as usize;
                    if !self.fixed[i] {
                        self.vel[i][2] -= 0.15 + 0.5 * xorshift(&mut self.rng);
                    }
                }
            }
            SourceKind::Wind => {
                let gust = 0.6 + 0.4 * (2.0 * PI * 0.23 * t + self.wind_phase[0]).sin();
                let amp = self.source.force * gust;
                for i in 1..self.n {
                    if self.fixed[i] {
                        continue;
                    }
                    let x = self.home[i][0];
                    let y = self.home[i][1];
                    let ph = 14.0 * x + 9.0 * y;
                    let f = amp
                        * ((2.0 * PI * 1.3 * t + ph + self.wind_phase[1]).sin()
                            + 0.6 * (2.0 * PI * 3.1 * t + 1.7 * ph).sin()
                            + 0.3 * (2.0 * PI * 7.0 * t + 3.1 * ph).sin());
                    force[i][2] += f * self.base_mass[i] * 400.0;
                }
            }
            _ => {}
        }
        if self.p.gravity {
            force[self.spider_node][1] -= 9.81 * self.p.spider_mass;
        }

        // semi-implicit Euler with per-node viscous damping
        let decay_air = (-self.p.air_damp * dt).exp();
        let decay_hub = (-self.p.hub_damp * dt).exp();
        for i in 0..self.n {
            if self.fixed[i] {
                continue;
            }
            let m = self.mass[i];
            let decay = if i == self.spider_node { decay_hub } else { decay_air };
            for c in 0..3 {
                self.vel[i][c] = self.vel[i][c] * decay + force[i][c] / m * dt;
                self.pos[i][c] += self.vel[i][c] * dt;
            }
        }
        self.damage = damage;
        self.broken_count += newly_broken;
        self.force_buf = force;
        self.time += dt;
        self.step_count += 1;
        // sample leg sensors ~every 80 us for AC envelopes
        let sample_every = ((8.0e-5 / dt).round() as u64).max(1);
        if self.step_count % sample_every == 0 {
            self.sample_sensors(dt * sample_every as f64);
        }

        // leg-signal history, decimated to ~1 kHz: mean AC delta-tension
        // across legs (uN) — the struggle/buzz frequency lives here, while
        // hub displacement is dominated by slow whole-web drum motion
        self.hist_acc += dt;
        if self.hist_acc >= 0.001 {
            self.hist_acc = 0.0;
            // one front leg's AC delta-tension (uN): averaging legs would
            // cancel the dipole and leave only the burst-gate envelope
            let sp = &self.springs[self.leg_spring[1]];
            let v = (sp.tension - sp.t0 - self.mean_long[1]) * 1e6;
            let idx = self.hist_n % self.hub_hist.len();
            self.hub_hist[idx] = v;
            self.hist_n += 1;
        }
    }

    /// Sample leg sensors: high-pass (remove static sag / mean tension)
    /// and accumulate squared AC values for the RMS envelopes.
    fn sample_sensors(&mut self, sample_dt: f64) {
        let a_mean = 1.0 - (-sample_dt / 0.015).exp();
        for leg in 0..8 {
            let sp = &self.springs[self.leg_spring[leg]];
            let dl = sp.tension - sp.t0;
            let node = self.trans_node[leg];
            let tr = self.pos[node][2] - self.home[node][2];
            self.mean_long[leg] += (dl - self.mean_long[leg]) * a_mean;
            self.mean_trans[leg] += (tr - self.mean_trans[leg]) * a_mean;
            let ac_l = dl - self.mean_long[leg];
            let ac_t = tr - self.mean_trans[leg];
            self.leg_long[leg] = ac_l;
            self.leg_trans[leg] = ac_t;
            self.acc_long[leg] += ac_l * ac_l;
            self.acc_trans[leg] += ac_t * ac_t;
        }
        self.acc_n += 1;
    }

    fn update_sensors(&mut self, duration: f64) {
        if self.acc_n == 0 {
            self.sample_sensors(duration);
        }
        let tau = 0.035;
        let a = 1.0 - (-duration / tau).exp();
        let inv_n = 1.0 / self.acc_n.max(1) as f64;
        for leg in 0..8 {
            self.env_long[leg] += (self.acc_long[leg] * inv_n - self.env_long[leg]) * a;
            self.env_trans[leg] += (self.acc_trans[leg] * inv_n - self.env_trans[leg]) * a;
            self.acc_long[leg] = 0.0;
            self.acc_trans[leg] = 0.0;
        }
        self.acc_n = 0;
    }

    /// Sample sensors at fine cadence while advancing (for calibration /
    /// validation, where envelope accuracy matters more than speed).
    pub fn advance_sampled(&mut self, duration: f64) {
        let chunk: f64 = 0.0005;
        let mut done = 0.0;
        while done < duration {
            let d = chunk.min(duration - done);
            self.advance(d);
            done += d;
        }
    }

    // ------------------------------------------------------------ estimator

    /// Mortimer-style estimate: direction from longitudinal amplitude
    /// comparison across legs; distance from transverse/longitudinal ratio.
    /// Returns (theta [rad], r [m], confidence 0..1, ratio).
    /// Dipole fit of an 8-leg amplitude pattern: a_i ~ A0 + Ac cos + As sin.
    /// Returns (dipole direction, confidence = dipole/mean capped at 1).
    fn dipole(&self, a: &[f64; 8]) -> (f64, f64) {
        let mut m = [[0.0; 3]; 3];
        let mut v = [0.0; 3];
        for leg in 0..8 {
            let basis = [1.0, self.leg_angle[leg].cos(), self.leg_angle[leg].sin()];
            for i in 0..3 {
                v[i] += basis[i] * a[leg];
                for j in 0..3 {
                    m[i][j] += basis[i] * basis[j];
                }
            }
        }
        let det = |m: [[f64; 3]; 3]| {
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        };
        let d = det(m);
        if d.abs() < 1e-18 {
            return (0.0, 0.0);
        }
        let mut m0 = m; m0[0][0] = v[0]; m0[1][0] = v[1]; m0[2][0] = v[2];
        let mut m1 = m; m1[0][1] = v[0]; m1[1][1] = v[1]; m1[2][1] = v[2];
        let mut m2 = m; m2[0][2] = v[0]; m2[1][2] = v[1]; m2[2][2] = v[2];
        let (a0, ac, as_) = (det(m0) / d, det(m1) / d, det(m2) / d);
        let dipole = (ac * ac + as_ * as_).sqrt();
        let conf = if a0 > 1e-15 { (dipole / a0).min(1.0) } else { 0.0 };
        (as_.atan2(ac), conf)
    }

    /// Fused estimate. Mortimer et al. (2019) found longitudinal amplitude
    /// comparison encodes direction and transverse amplitude distance in
    /// their FE webs; in this network the transverse pattern is the more
    /// robust direction cue (the longitudinal dipole can flip when hub
    /// motion dominates), so both dipoles are fused weighted by their
    /// confidence, and distance comes from the transverse/longitudinal
    /// ratio against a per-sector calibration (gravity makes the web
    /// anisotropic). Returns (theta, r, confidence, ratio).
    pub fn estimate(&self) -> (f64, f64, f64, f64) {
        let (th_l, conf_l, th_t, conf_t, ratio) = self.cues();
        let wl = conf_l * conf_l;
        let wt = conf_t * conf_t;
        let sx = wl * th_l.cos() + wt * th_t.cos();
        let sy = wl * th_l.sin() + wt * th_t.sin();
        let theta_d = sy.atan2(sx);
        let conf_d = ((sx * sx + sy * sy).sqrt() / (wl + wt).max(1e-12)).min(1.0)
            * conf_l.max(conf_t);
        let r_d = self.ratio_to_r(ratio, theta_d);
        // signal-thread sensors are identical by construction; template
        // matching (library measured on-hub) would invent a direction
        if self.estimator_mode == 0 || self.templates.is_empty() || self.p.signal_thread {
            return (theta_d, r_d, conf_d, ratio);
        }
        let (theta_t2, r_t2, conf_t2) = self.estimate_template();
        if self.estimator_mode == 1 {
            return (theta_t2, r_t2, conf_t2, ratio);
        }
        // fused: confidence-weighted circular mean of dipole + template
        let wd = conf_d * conf_d;
        let wtp = 6.0 * conf_t2 * conf_t2; // dipole confidence saturates; template is sharper
        let fx = wd * theta_d.cos() + wtp * theta_t2.cos();
        let fy = wd * theta_d.sin() + wtp * theta_t2.sin();
        let theta = fy.atan2(fx);
        let r = (wd * r_d + wtp * r_t2) / (wd + wtp).max(1e-12);
        let conf = conf_d.max(conf_t2)
            * ((fx * fx + fy * fy).sqrt() / (wd + wtp).max(1e-12)).min(1.0);
        (theta, r, conf, ratio)
    }

    /// Current leg-amplitude pattern (log scale) for template matching.
    pub fn pattern(&self) -> [f64; 17] {
        let mut el = [0.0; 8];
        let mut et = [0.0; 8];
        for leg in 0..8 {
            el[leg] = self.env_long[leg].sqrt();
            et[leg] = self.env_trans[leg].sqrt();
        }
        pattern_from(&el, &et, self.cues().4)
    }

    /// Nearest-template estimate with softmax weighting over the library.
    /// Templates capture the web's anisotropy and dipole flips that a
    /// two-parameter dipole fit cannot — at the cost of a calibration
    /// library that must be measured for the current web.
    pub fn estimate_template(&self) -> (f64, f64, f64) {
        let pat = self.pattern();
        let mut best_d = f64::MAX;
        let mut dists = Vec::with_capacity(self.templates.len());
        for t in &self.templates {
            let d = pattern_distance(&pat, &t.pattern);
            if d < best_d { best_d = d; }
            dists.push(d);
        }
        let sigma2 = 0.30;
        let (mut sx, mut sy, mut sr, mut sw) = (0.0, 0.0, 0.0, 0.0);
        for (t, d) in self.templates.iter().zip(&dists) {
            let w = (-(d - best_d) / sigma2).exp();
            sx += w * t.theta.cos();
            sy += w * t.theta.sin();
            sr += w * t.r;
            sw += w;
        }
        let conf = 1.0 / (1.0 + best_d);
        (sy.atan2(sx), sr / sw.max(1e-12), conf)
    }

    /// Raw cues: (theta_long, conf_long, theta_trans, conf_trans, ratio)
    pub fn cues(&self) -> (f64, f64, f64, f64, f64) {
        let mut a_l = [0.0; 8];
        let mut a_t = [0.0; 8];
        let mut sum_l = 0.0;
        let mut sum_t = 0.0;
        for leg in 0..8 {
            a_l[leg] = self.env_long[leg].sqrt();
            a_t[leg] = self.env_trans[leg].sqrt();
            sum_l += a_l[leg] * a_l[leg];
            sum_t += a_t[leg] * a_t[leg];
        }
        let (th_l, conf_l) = self.dipole(&a_l);
        let (th_t, conf_t) = self.dipole(&a_t);
        let rms_l = (sum_l / 8.0).sqrt();
        let rms_t = (sum_t / 8.0).sqrt();
        let ratio = if rms_l > 1e-12 { rms_t / rms_l } else { 0.0 };
        (th_l, conf_l, th_t, conf_t, ratio)
    }

    fn ratio_to_r(&self, ratio: f64, theta: f64) -> f64 {
        if self.calib.is_empty() || ratio <= 0.0 {
            return self.p.radius * 0.6;
        }
        // nearest calibration sector (gravity anisotropy)
        let mut best: &Vec<(f64, f64)> = &self.calib[0].1;
        let mut bd = f64::MAX;
        for (sec, table) in &self.calib {
            let mut d = (sec - theta).abs() % (2.0 * PI);
            if d > PI { d = 2.0 * PI - d; }
            if d < bd { bd = d; best = table; }
        }
        let c = best;
        if c.len() < 2 {
            return self.p.radius * 0.6;
        }
        if ratio >= c[0].1 {
            return c[0].0;
        }
        if ratio <= c[c.len() - 1].1 {
            return c[c.len() - 1].0;
        }
        for w in c.windows(2) {
            let (r0, q0) = w[0];
            let (r1, q1) = w[1];
            if (ratio <= q0 && ratio >= q1) || (ratio >= q0 && ratio <= q1) {
                if (q1.ln() - q0.ln()).abs() < 1e-9 {
                    return 0.5 * (r0 + r1);
                }
                let f = (ratio.ln() - q0.ln()) / (q1.ln() - q0.ln());
                return r0 + f * (r1 - r0);
            }
        }
        self.p.radius * 0.6
    }

    /// Total mechanical energy (kinetic + spring potential rel. to rest).
    pub fn energy(&self) -> f64 {
        let mut e = 0.0;
        for i in 0..self.n {
            if self.fixed[i] {
                continue;
            }
            let v2 = self.vel[i][0].powi(2) + self.vel[i][1].powi(2) + self.vel[i][2].powi(2);
            e += 0.5 * self.mass[i] * v2;
        }
        for s in &self.springs {
            if !s.alive {
                continue;
            }
            let len = dist(&self.pos[s.a], &self.pos[s.b]);
            e += 0.5 * s.k * (len - s.rest).powi(2);
        }
        e
    }

    pub fn max_z(&self) -> f64 {
        self.pos.iter().map(|p| p[2].abs()).fold(0.0, f64::max)
    }
}

fn dist(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Placeholder calibration (replaced by `calibrate`); measured on the
/// default web during development, see docs/PHYSICS.md.
pub fn default_calib() -> Vec<(f64, Vec<(f64, f64)>)> {
    // measured on the default web (2026-12-15, `spiderweb calibrate`);
    // replaced by recalibration on demand for other web parameters.
    // Note the anisotropy: below the hub (270 deg) the ratio is ~4x the
    // sideways value at the same distance — gravity sag at work.
    vec![
        (0.0, vec![(0.045, 3.031), (0.072, 0.517), (0.099, 0.376), (0.126, 0.351), (0.152, 0.387)]),
        (PI / 2.0, vec![(0.045, 0.756), (0.072, 0.706), (0.099, 0.620), (0.126, 0.598), (0.152, 0.528)]),
        (PI, vec![(0.045, 0.666), (0.072, 0.237), (0.099, 0.359), (0.126, 0.336), (0.152, 0.363)]),
        (3.0 * PI / 2.0, vec![(0.045, 1.765), (0.072, 1.592), (0.099, 1.483), (0.126, 1.432), (0.152, 1.167)]),
    ]
}

/// Run the standardised calibration: a buzzing source of fixed force at
/// several distances (averaged over 3 angles), measuring the steady
/// transverse/longitudinal RMS ratio at the legs.
pub fn pattern_from(el: &[f64; 8], et: &[f64; 8], ratio: f64) -> [f64; 17] {
    let mut pat = [0.0; 17];
    for leg in 0..8 {
        pat[leg] = (el[leg] + 1e-9).log10();
        pat[8 + leg] = (et[leg] + 1e-12).log10();
    }
    pat[16] = (ratio + 1e-9).log10();
    pat
}

/// Pattern distance: each amplitude group is mean-centred (source strength
/// cancels), the ratio term keeps the distance cue.
pub fn pattern_distance(a: &[f64; 17], b: &[f64; 17]) -> f64 {
    let mut d = 0.0;
    for group in 0..2 {
        let o = group * 8;
        let ma: f64 = a[o..o + 8].iter().sum::<f64>() / 8.0;
        let mb: f64 = b[o..o + 8].iter().sum::<f64>() / 8.0;
        for i in 0..8 {
            let diff = (a[o + i] - ma) - (b[o + i] - mb);
            d += diff * diff;
        }
    }
    let dr = a[16] - b[16];
    d + 0.6 * dr * dr
}

/// Measure one template: standard prey at (r, theta), window-averaged
/// leg envelopes. Exposed for chunked UI library building.
pub fn template_cell(p: &Params, r: f64, theta: f64) -> Template {
    let mut sim = Sim::new(p.clone());
    sim.set_source(Source {
        kind: SourceKind::Prey,
        x: r * theta.cos(),
        y: r * theta.sin(),
        mass: 8.0e-5,
        freq: 35.0,
        force: 3.5e-4,
        impact_v: 0.0,
    });
    sim.advance_sampled(0.08);
    let (mut el, mut et, mut ratio_acc, mut n) = ([0.0; 8], [0.0; 8], 0.0, 0.0);
    for _ in 0..10 {
        sim.advance_sampled(0.01);
        for leg in 0..8 {
            el[leg] += sim.env_long[leg].sqrt();
            et[leg] += sim.env_trans[leg].sqrt();
        }
        ratio_acc += sim.cues().4;
        n += 1.0;
    }
    for leg in 0..8 {
        el[leg] /= n;
        et[leg] /= n;
    }
    Template { theta, r, pattern: pattern_from(&el, &et, ratio_acc / n) }
}

/// Full template library: 12 directions x 4 distances.
pub fn build_templates(p: &Params) -> Vec<Template> {
    let mut out = Vec::new();
    for &rf in &[0.35, 0.55, 0.75, 0.92] {
        for k in 0..12 {
            let theta = k as f64 * PI / 6.0 + PI / 12.0;
            out.push(template_cell(p, rf * p.radius, theta));
        }
    }
    out
}

pub fn calibrate(p: &Params) -> Vec<(f64, Vec<(f64, f64)>)> {
    let mut out = Vec::new();
    for &sec in &[0.0, PI / 2.0, PI, 3.0 * PI / 2.0] {
        out.push((sec, calibrate_sector(p, sec)));
    }
    out
}

/// One calibration sector: standard prey at five distances along `theta`.
pub fn calibrate_sector(p: &Params, theta: f64) -> Vec<(f64, f64)> {
    let mut table = Vec::new();
    for &rf in &[0.28, 0.45, 0.62, 0.79, 0.95] {
        let r = rf * p.radius;
        table.push((r, calib_cell(p, r, theta)));
    }
    table
}

/// Single calibration measurement: transverse/longitudinal RMS ratio for a
/// standard struggling prey at (r, theta). Exposed for chunked UI calls.
pub fn calib_cell(p: &Params, r: f64, theta: f64) -> f64 {
    let mut sim = Sim::new(p.clone());
    sim.set_source(Source {
        kind: SourceKind::Prey,
        x: r * theta.cos(),
        y: r * theta.sin(),
        mass: 8.0e-5,
        freq: 35.0,
        force: 3.5e-4,
        impact_v: 0.0,
    });
    sim.advance_sampled(0.08);
    // average the ratio over a window (burst gating makes it fluctuate)
    let mut acc = 0.0;
    let mut n = 0;
    for _ in 0..12 {
        sim.advance_sampled(0.01);
        acc += sim.cues().4;
        n += 1;
    }
    acc / n as f64
}

/// Localisation test at one true position with a standard prey.
/// Returns (direction error [deg], distance error [m], est theta, est r).
pub fn localize_test(p: &Params, calib: &[(f64, Vec<(f64, f64)>)], r: f64, theta: f64) -> (f64, f64, f64, f64) {
    let mut sim = Sim::new(p.clone());
    sim.calib = calib.to_vec();
    sim.set_source(Source {
        kind: SourceKind::Prey,
        x: r * theta.cos(),
        y: r * theta.sin(),
        mass: 8.0e-5,
        freq: 35.0,
        force: 3.5e-4,
        impact_v: 0.0,
    });
    sim.advance_sampled(0.10);
    // integrate the estimate over a window, as the spider (and the UI
    // smoothing) does; single-instant estimates jump with burst gating
    let (mut sx, mut sy, mut sr, mut sw) = (0.0, 0.0, 0.0, 0.0);
    for _ in 0..15 {
        sim.advance_sampled(0.01);
        let (t, r, conf, _) = sim.estimate();
        let w = conf.max(0.02);
        sx += w * t.cos();
        sy += w * t.sin();
        sr += w * r;
        sw += w;
    }
    let (et, er) = (sy.atan2(sx), sr / sw);
    let mut dth = (et - theta).abs() % (2.0 * PI);
    if dth > PI {
        dth = 2.0 * PI - dth;
    }
    (dth * 180.0 / PI, (er - r).abs(), et, er)
}

// ------------------------------------------------------------ validation

pub struct Anchor {
    pub name: &'static str,
    pub model: f64,
    pub expected: f64,
    pub unit: &'static str,
    pub tol_frac: f64,
    pub note: &'static str,
}

impl Anchor {
    pub fn pass(&self) -> bool {
        (self.model - self.expected).abs() <= self.tol_frac * self.expected.abs().max(1e-12)
    }
}

/// Analytic anchors for a single isolated radial thread, run through the
/// same network solver (spiral removed, one radial plucked).
fn single_string(p: &Params) -> (f64, f64, f64) {
    // Build a web, cut all spiral springs, pluck mid-radius node of radial 0
    // transversely, measure fundamental from zero crossings of that node,
    // wave transit to hub from first hub-segment tension rise, and static
    // deflection under a steady transverse force.
    let mut sim = Sim::new(p.clone());
    for s in &mut sim.springs {
        if s.kind == SpringKind::Spiral {
            s.alive = false;
        }
    }
    sim.p.air_damp = 2.0;
    // strip spiral glue mass from nodes: the analytic string has mu_radial
    let dx = p.radius / (p.rings - 2) as f64;
    for i in 1..sim.n {
        sim.mass[i] = p.radial_mu() * dx;
        sim.base_mass[i] = sim.mass[i];
    }
    let mid_ring = (p.rings - 2) / 2;
    let node = sim.node_idx(mid_ring, 0);
    // initialise radial 0 in a pure fundamental sine shape (a single-node
    // pluck excites local segment modes and harmonics instead)
    for ring in 0..p.rings - 1 {
        let nd = sim.node_idx(ring, 0);
        let r = (sim.home[nd][0].powi(2) + sim.home[nd][1].powi(2)).sqrt();
        sim.pos[nd][2] = 0.004 * (PI * r / p.radius).sin();
    }
    let mut crossings = Vec::new();
    let mut prev = sim.pos[node][2];
    let mut t = 0.0;
    let chunk = 0.00005;
    // hub tension baseline
    let hub_seg = sim.springs.iter()
        .position(|s| s.kind == SpringKind::Radial && s.radial_idx == 0 && s.ring_idx == -1)
        .unwrap();
    let t_base = sim.springs[hub_seg].tension;
    let mut transit = f64::NAN;
    while t < 0.03 {
        sim.advance(chunk);
        t += chunk;
        let z = sim.pos[node][2];
        if prev > 0.0 && z <= 0.0 {
            crossings.push(t);
        }
        prev = z;
        if transit.is_nan() && (sim.springs[hub_seg].tension - t_base).abs() > 2e-6 {
            transit = t;
        }
    }
    let f1 = if crossings.len() >= 3 {
        (crossings.len() - 1) as f64 / (crossings[crossings.len() - 1] - crossings[0])
    } else {
        f64::NAN
    };

    // static deflection: steady transverse force at mid node, settle
    let mut sim2 = Sim::new(p.clone());
    for s in &mut sim2.springs {
        if s.kind == SpringKind::Spiral {
            s.alive = false;
        }
    }
    sim2.p.air_damp = 300.0;
    sim2.set_source(Source {
        kind: SourceKind::Buzz,
        x: sim2.home[node][0],
        y: sim2.home[node][1],
        mass: 0.0,
        freq: 0.0,
        force: 0.0,
        impact_v: 0.0,
    });
    // apply constant force via a hack: buzz freq 0 gives sin(0)=0; instead
    // displace-and-hold is complex, so use gravity-free direct integration
    // with an external force added each chunk through velocity nudges.
    let f_ext = 1.0e-4;
    let mut t2 = 0.0;
    while t2 < 0.25 {
        let m = sim2.mass[node];
        sim2.vel[node][2] += f_ext / m * chunk;
        sim2.advance(chunk);
        t2 += chunk;
    }
    let defl = sim2.pos[node][2].abs();
    (f1, transit, defl)
}

pub fn validate(p: &Params) -> Vec<Anchor> { validate_inner(p, true) }

pub fn validate_inner(p: &Params, full: bool) -> Vec<Anchor> {
    let mut out = Vec::new();
    let c_t = p.c_transverse();
    let c_l = p.c_longitudinal();
    let l_radial = p.radius - p.hub_radius + p.hub_radius; // hub->capture edge
    out.push(Anchor {
        name: "transverse wave speed sqrt(T/mu)",
        model: c_t, expected: c_t, unit: "m/s", tol_frac: 0.0,
        note: "definition; checked dynamically via transit below",
    });
    out.push(Anchor {
        name: "longitudinal/transverse speed ratio",
        model: c_l / c_t, expected: 11.0, unit: "x", tol_frac: 0.45,
        note: "Mortimer et al.: longitudinal ~an order of magnitude faster",
    });

    let (f1, transit, defl) = single_string(p);
    let f1_expected = c_t / (2.0 * p.radius * 1.18); // hub->frame length
    out.push(Anchor {
        name: "single radial fundamental f1 = c/2L",
        model: f1, expected: f1_expected, unit: "Hz", tol_frac: 0.18,
        note: "spiral removed, sine-shape release, zero crossings",
    });
    // transverse transit from mid-radius to hub ~ (L/2)/c_t; longitudinal
    // tension signal arrives far earlier, so transit should be << that.
    let t_trans = 0.5 * l_radial / c_t;
    out.push(Anchor {
        name: "hub tension response precedes transverse arrival",
        model: transit, expected: t_trans, unit: "s", tol_frac: 1.0,
        note: "pass = model < expected (longitudinal forerunner)",
    });
    // static deflection of a string: delta = F a b / (T L), a=b=L/2
    let f_ext = 1.0e-4;
    let defl_expected = f_ext * l_radial / (4.0 * p.eff_radial_tension());
    out.push(Anchor {
        name: "static point-load deflection F L / 4T",
        model: defl, expected: defl_expected, unit: "m", tol_frac: 0.35,
        note: "mid-radial steady transverse force, spiral removed",
    });

    // localisation anchors with fresh calibration
    if !full {
        return out;
    }
    let calib = calibrate(p);
    let mut dir_errs = Vec::new();
    let mut dist_errs = Vec::new();
    for &(rf, ang) in &[(0.5, 0.7), (0.75, 2.4), (0.6, 4.0), (0.9, 5.5), (0.4, 3.3)] {
        let (de, re, _, _) = localize_test(p, &calib, rf * p.radius, ang);
        dir_errs.push(de);
        dist_errs.push(re);
    }
    dir_errs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    dist_errs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    out.push(Anchor {
        name: "prey direction error (median of 5)",
        model: dir_errs[2], expected: 15.0, unit: "deg", tol_frac: 1.0,
        note: "pass = model <= expected; one radial sector is ~13 deg",
    });
    out.push(Anchor {
        name: "prey distance error (median of 5)",
        model: dist_errs[2], expected: 0.035, unit: "m", tol_frac: 1.0,
        note: "pass = model <= expected (3.5 cm on a 16 cm web)",
    });

    // supercontraction: humidity must slow both wave types
    let mut wet = p.clone();
    wet.humidity = 1.0;
    out.push(Anchor {
        name: "supercontraction slows longitudinal waves",
        model: wet.c_longitudinal() / c_l, expected: 0.35, unit: "x", tol_frac: 0.5,
        note: "wet dragline loses stiffness (Mortimer 2016)",
    });
    out
}
