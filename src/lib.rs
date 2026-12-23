//! Spider-web vibration lab — core physics.
//!
//! An orb web modelled as a prestressed mass–spring network:
//! stiff, highly tensioned radial threads (major ampullate silk) carry
//! vibrations to the hub; the compliant, heavily damped capture spiral
//! (flagelliform + glue) couples radials and absorbs energy. A spider at
//! the hub reads eight leg sensors. Following Mortimer et al. (2019),
//! prey direction and distance are estimated by comparing longitudinal
//! (tension) and transverse vibration amplitude between the legs.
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
    pub air_drag: f64,        // aerodynamic drag multiplier (1 = slender-cylinder theory)
    pub spider_mass: f64,     // effective hub (spider) mass [kg]
    pub hub_damp: f64,        // hub damping to ground via legs [1/s]
    pub gravity: bool,        // in-plane gravity on prey + spider (vertical web)
    pub free_sector: bool,    // Zygiella-style missing capture sector
    pub humidity: f64,        // 0..1 supercontraction: lowers E and tension
    pub sensor_radius: f64,   // leg reach [m]: legs read the ring nearest this radius
    pub signal_thread: bool,  // Zygiella retreat: spider off-hub on a signal thread
    pub failure: bool,        // nonlinear silk + thread breaking / fatigue
    pub glue: bool,           // glue-droplet viscoelastic spiral microstructure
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
            air_drag: 1.0,
            spider_mass: 3.0e-4, // adult Araneus that these tensions keep taut
            hub_damp: 150.0,     // legs: near-critical for the ~10 Hz hub bounce
            gravity: true,
            free_sector: false,
            humidity: 0.0,
            sensor_radius: 0.030,
            signal_thread: false,
            failure: true,
            glue: true,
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
    /// Aerodynamic drag per unit length per unit speed on a thread of
    /// diameter `d` [N s/m^2]: Lamb/Oseen slender-cylinder result
    /// f = 4 pi mu / (1/2 - gamma + ln(8/Re)) at a reference 0.1 m/s. The
    /// logarithm makes it insensitive to that choice. On a 3 um thread this
    /// is a damping rate of thousands per second, while a fly or spider
    /// barely notices the air: drag belongs to the silk, not to every node.
    pub fn drag_per_length(&self, d: f64) -> f64 {
        const AIR_MU: f64 = 1.8e-5;
        const AIR_RHO: f64 = 1.2;
        let re = AIR_RHO * 0.1 * d / AIR_MU;
        self.air_drag * 4.0 * PI * AIR_MU / (0.5 - 0.5772 + (8.0 / re).ln())
    }
    /// Radius of node ring `ring` in the as-built web [m].
    pub fn ring_radius(&self, ring: usize) -> f64 {
        if ring + 1 >= self.rings {
            return self.radius * FRAME_RATIO;
        }
        let g = ring as f64 / (self.rings - 2) as f64;
        self.hub_radius + (self.radius - self.hub_radius) * g.powf(1.08)
    }
    /// As-built angle of a node: slight drift per ring mimics a spiral.
    pub fn node_angle(&self, ring: usize, rad: usize) -> f64 {
        2.0 * PI / self.radials as f64
            * (rad as f64 + 0.35 * ring as f64 / self.rings as f64)
    }
    /// Ring whose outgoing radial segment the legs read. Chosen by leg
    /// reach, so changing the ring count does not move the sensors.
    pub fn sensor_ring(&self) -> usize {
        (1..self.rings - 2)
            .min_by(|&a, &b| {
                let da = (self.ring_radius(a) - self.sensor_radius).abs();
                let db = (self.ring_radius(b) - self.sensor_radius).abs();
                da.total_cmp(&db)
            })
            .unwrap_or(1)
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

/// Frame radius / capture radius.
pub const FRAME_RATIO: f64 = 1.18;
const G: f64 = 9.81;
/// Strain-stiffening coefficients: T = k x (1 + beta e^2).
const BETA_RADIAL: f64 = 25.0;
const BETA_SPIRAL: f64 = 1.5;
/// Glue Maxwell arm (D20): k_g = GLUE_K * k_spiral, relaxation GLUE_TAU.
const GLUE_K: f64 = 15.0;
const GLUE_TAU: f64 = 0.6e-3;

/// Smallest absolute angle between two directions [rad], 0..pi.
pub fn ang_diff(a: f64, b: f64) -> f64 {
    let d = (a - b).abs() % (2.0 * PI);
    d.min(2.0 * PI - d)
}

/// Median (mean of the middle pair for even counts).
pub fn median(v: &[f64]) -> f64 {
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    match s.len() {
        0 => f64::NAN,
        n if n % 2 == 1 => s[n / 2],
        n => 0.5 * (s[n / 2 - 1] + s[n / 2]),
    }
}

// ---------------------------------------------------------------- source

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum SourceKind {
    None,
    Prey,  // struggling insect: burst envelope, broadband
    Buzz,  // wing buzz: continuous, higher frequency
    Mate,  // courtship plucks by an attached male at the web edge
    Wind,  // distributed aerodynamic forcing
    Rain,  // random droplet impulses
    Pluck, // single touch (experiment)
}

impl SourceKind {
    /// Sources that are a body stuck to the web at (x, y).
    pub fn is_body(self) -> bool {
        matches!(self, SourceKind::Prey | SourceKind::Buzz | SourceKind::Mate)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Source {
    pub kind: SourceKind,
    pub x: f64,
    pub y: f64,
    pub mass: f64,      // attached mass [kg] (prey)
    pub freq: f64,      // struggle / buzz frequency [Hz]
    /// Force amplitude [N]. For Wind it sets the gust speed instead:
    /// 1 mN on this scale = 1 m/s of air velocity.
    pub force: f64,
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
    len_fatigue: f64,   // length above which fatigue damage accumulates [m]
    pub base_strain: f64, // equilibrium strain after settle (fatigue reference)
    pub radial_idx: i32, // which radial (for Radial springs), else -1
    pub ring_idx: i32,   // inner ring index of the segment
    pub glue_force: f64, // Maxwell-arm force in capture spiral [N] (D20)
}

impl Spring {
    #[inline]
    fn beta(&self) -> f64 {
        match self.kind { SpringKind::Radial => BETA_RADIAL, SpringKind::Spiral => BETA_SPIRAL }
    }
    fn breaking_strain(&self) -> f64 {
        match self.kind { SpringKind::Radial => 0.30, SpringKind::Spiral => 1.20 }
    }
    /// Static tension at length `len`: dragline stiffens strongly at high
    /// strain, flagelliform much less; zero when slack.
    #[inline]
    pub fn elastic_tension(&self, len: f64) -> f64 {
        let x = len - self.rest;
        if x <= 0.0 {
            return 0.0;
        }
        let e = x / self.rest;
        self.k * x * (1.0 + self.beta() * e * e)
    }
    /// Integral of `elastic_tension` from rest.
    fn elastic_energy(&self, len: f64) -> f64 {
        let x = (len - self.rest).max(0.0);
        let e2 = (x / self.rest).powi(2);
        0.5 * self.k * x * x * (1.0 + 0.5 * self.beta() * e2)
    }
}

#[derive(Clone, Debug)]
pub struct Template {
    pub theta: f64,
    pub r: f64, // distance as a fraction of the capture radius
    pub pattern: [f64; 16], // log10 env_long[8], log10 env_trans[8]
}

include!("templates_default.rs");

/// Turn-and-run hunt behaviour (D15). Decisions use ONLY estimate()
/// output accumulated during the listen phase; ground-truth prey position
/// is read solely to score grab vs miss, never to steer.
#[derive(Clone, Copy, Debug)]
pub struct Hunt {
    pub state: u8, // 0 idle, 1 listen, 2 turn, 3 run, 4 grabbed, 5 missed
    pub x: f64,
    pub y: f64,
    pub heading: f64,
    pub target_theta: f64,
    pub target_r: f64,
    pub conf: f64,
    pub outcome: u8, // 0 none, 1 grab, 2 miss, 3 prey escaped first
    pub attempts: u32,
    pub successes: u32,
    timer: f64,
    acc_sx: f64,
    acc_sy: f64,
    acc_sr: f64,
    acc_sw: f64,
    acc_conf: f64,
}

impl Default for Hunt {
    fn default() -> Self {
        Hunt {
            state: 0, x: 0.0, y: 0.0, heading: -PI / 2.0,
            target_theta: 0.0, target_r: 0.0, conf: 0.0, outcome: 0,
            attempts: 0, successes: 0,
            timer: 0.0, acc_sx: 0.0, acc_sy: 0.0, acc_sr: 0.0,
            acc_sw: 0.0, acc_conf: 0.0,
        }
    }
}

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
    /// Per-leg AC delta-tension history [uN], same 1 kHz cadence: the
    /// classifier reads the strongest leg (a fixed front leg can sit in a
    /// node of the pattern and see almost nothing).
    pub leg_hist: Vec<[f64; 8]>,
    /// Per-leg transverse displacement history [um] (AC, mean removed):
    /// the classifier's signal — delta-tension history is dominated by
    /// quasi-static sag drift, transverse displacement carries the
    /// source frequency.
    pub trans_hist: Vec<[f64; 8]>,
    hist_acc: f64,
    hist_n: usize,
    /// Leg patterns measured at known positions on this kind of web.
    pub templates: Vec<Template>,
    pub estimator_mode: u8, // 0 dipole, 1 template, 2 fused
    pub spider_node: usize,
    pub trans_node: [usize; 8],
    pub broken_count: usize,
    pub escape_progress: f64,
    pub escaped: bool,
    pub hunt: Hunt,
    damage: Vec<f64>,
    wind_phase: [f64; 4],
    drag: Vec<f64>,      // aerodynamic drag coefficient per node [N s/m]
    decay: Vec<f64>,     // per-step velocity decay per node
    dt_over_m: Vec<f64>, // dt / mass, 0 for fixed nodes
    /// Angles of the sensed points as seen from the hub [rad].
    pub sensor_angle: [f64; 8],
    t_debt: f64,         // simulated time requested but not yet stepped
    env_time: f64,       // time since the last envelope update
    src_t0: f64,         // time the source was placed
    drop: (usize, f64),  // raindrop in progress: node, impact time
    drop_j: f64,         // its momentum [N s]
    force_buf: Vec<[f64; 3]>,
    leg_spring: [usize; 8],
    mean_long: [f64; 8],
    mean_trans: [f64; 8],
    acc_long: [f64; 8],
    acc_trans: [f64; 8],
    acc_n: usize,
    step_count: u64,
    rain_timer: f64,
}

fn xorshift(state: &mut u64) -> f64 {
    let mut x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    (x >> 11) as f64 / (1u64 << 53) as f64
}

/// Unit half-sine pulse of length `width` starting at t = 0.
fn half_sine(t: f64, width: f64) -> f64 {
    if t >= 0.0 && t < width { (PI * t / width).sin() } else { 0.0 }
}

/// Radial thread whose node on `ring` lies closest to direction `angle`.
fn nearest_radial(p: &Params, ring: usize, angle: f64) -> usize {
    (0..p.radials)
        .min_by(|&a, &b| ang_diff(p.node_angle(ring, a), angle)
            .total_cmp(&ang_diff(p.node_angle(ring, b), angle)))
        .unwrap_or(0)
}

/// Pool-adjacent-violators: the non-increasing curve closest to `curve` in
/// the least-squares sense.
fn non_increasing(curve: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut blocks: Vec<(f64, usize)> = Vec::new(); // (mean, count)
    for &(_, q) in curve {
        blocks.push((q, 1));
        while blocks.len() > 1 && blocks[blocks.len() - 1].0 > blocks[blocks.len() - 2].0 {
            let (b, nb) = blocks.pop().unwrap();
            let (a, na) = blocks.pop().unwrap();
            blocks.push(((a * na as f64 + b * nb as f64) / (na + nb) as f64, na + nb));
        }
    }
    let q = blocks.iter().flat_map(|&(m, n)| std::iter::repeat(m).take(n));
    curve.iter().map(|t| t.0).zip(q).collect()
}

/// Transverse contrast of a log10 pattern: strongest leg / geometric mean.
pub fn contrast_of(pattern: &[f64; 16]) -> f64 {
    let t = &pattern[8..];
    let max = t.iter().copied().fold(f64::MIN, f64::max);
    10f64.powf(max - t.iter().sum::<f64>() / 8.0)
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
        for ring in 0..rings {
            let r = p.ring_radius(ring);
            for rad in 0..r_count {
                let ang = p.node_angle(ring, rad);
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
        if p.signal_thread {
            // the retreat is a leaf or bark crevice: the spider sits on it
            // and holds the thread, it does not hang from the thread's end
            fixed[n - 1] = true;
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
                len_fatigue: f64::MAX,
                radial_idx, ring_idx,
                glue_force: 0.0,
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
        let mut drag = vec![0.0; n];
        let drag_radial = p.drag_per_length(p.radial_diam);
        let drag_spiral = p.drag_per_length(p.spiral_diam * p.spiral_mu_mult.sqrt());
        for s in &springs {
            let mu = match s.kind {
                SpringKind::Radial => p.radial_mu(),
                SpringKind::Spiral => p.spiral_mu(),
            };
            let m = 0.5 * mu * s.built;
            mass[s.a] += m;
            mass[s.b] += m;
            let c = 0.5 * s.built * match s.kind {
                SpringKind::Radial => drag_radial,
                SpringKind::Spiral => drag_spiral,
            };
            drag[s.a] += c;
            drag[s.b] += c;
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

        // Stability of the explicit step. With Gershgorin bounds per node,
        // K = 2 sum(k)/m and C = 2 sum(c)/m, semi-implicit Euler with an
        // explicit dashpot needs K dt^2 + 2 C dt < 4. The glue arm's
        // instantaneous stiffness counts towards K; the 0.7 margin leaves
        // room for strain stiffening (k_eff doubles near 11% radial strain).
        let mut k_sum = vec![0.0; n];
        let mut c_sum = vec![0.0; n];
        for s in &springs {
            let k = match s.kind {
                SpringKind::Spiral if p.glue => s.k * (1.0 + GLUE_K),
                _ => s.k,
            };
            for i in [s.a, s.b] {
                k_sum[i] += k;
                c_sum[i] += s.damp;
            }
        }
        let mut dt = 1.0e-5f64;
        for i in 0..n {
            if !fixed[i] {
                let k = 2.0 * k_sum[i] / mass[i];
                let c = 2.0 * c_sum[i] / mass[i];
                dt = dt.min(0.7 * 4.0 / (c + (c * c + 4.0 * k).sqrt()));
            }
        }

        let sensor_ring = p.sensor_ring();
        // eight legs: spider faces -y (down the web); legs spread in pairs
        let leg_offsets = [-0.35, 0.35, -0.95, 0.95, -1.85, 1.85, -2.75, 2.75];
        let mut leg_angle = [0.0; 8];
        let mut leg_radial = [0usize; 8];
        for i in 0..8 {
            let ang = -PI / 2.0 + leg_offsets[i];
            leg_angle[i] = ang;
            leg_radial[i] = nearest_radial(&p, sensor_ring, ang);
        }

        let mut trans_node = [0usize; 8];
        for leg in 0..8 {
            trans_node[leg] = if p.signal_thread {
                n - 2 // node before the retreat, on the signal thread
            } else {
                1 + sensor_ring * r_count + leg_radial[leg]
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
                        && s.radial_idx == leg_radial[leg] as i32 && s.ring_idx == sensor_ring as i32)
                    .unwrap_or(0)
            };
        }
        let mut sensor_angle = leg_angle;
        if !p.signal_thread {
            for leg in 0..8 {
                let q = pos[trans_node[leg]];
                sensor_angle[leg] = q[1].atan2(q[0]);
            }
        }
        let n_springs = springs.len();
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
            leg_hist: vec![[0.0; 8]; 1024],
            trans_hist: vec![[0.0; 8]; 1024],
            hist_acc: 0.0,
            hist_n: 0,
            templates: default_templates(),
            estimator_mode: 2,
            spider_node,
            trans_node,
            broken_count: 0,
            escape_progress: 0.0,
            escaped: false,
            hunt: Hunt::default(),
            damage: Vec::new(),
            wind_phase: [0.0, 1.7, 3.9, 5.3],
            drag,
            decay: vec![1.0; n],
            dt_over_m: vec![0.0; n],
            sensor_angle,
            t_debt: 0.0,
            env_time: 0.0,
            src_t0: 0.0,
            drop: (0, f64::MAX),
            drop_j: 0.0,
            force_buf: vec![[0.0; 3]; n],
            leg_spring,
            mean_long: [0.0; 8],
            mean_trans: [0.0; 8],
            acc_long: [0.0; 8],
            acc_trans: [0.0; 8],
            acc_n: 0,
            step_count: 0,
            rain_timer: 0.0,
            p,
        };
        sim.damage = vec![0.0; n_springs];
        sim.update_node_coeffs();
        sim.relax();
        sim.home = sim.pos.clone();
        // record equilibrium strain per thread: inner spiral segments sit
        // at high strain at rest, fatigue must be relative to that
        for s in &mut sim.springs {
            s.base_strain = dist(&sim.pos[s.a], &sim.pos[s.b]) / s.rest - 1.0;
            let margin = match s.kind { SpringKind::Radial => 0.06, SpringKind::Spiral => 0.22 };
            s.len_fatigue = s.rest * (1.0 + s.base_strain + margin).min(1.0 + s.breaking_strain());
        }
        sim
    }

    pub fn node_idx(&self, ring: usize, rad: usize) -> usize {
        1 + ring * self.p.radials + (rad % self.p.radials)
    }

    /// Per-node step coefficients; call whenever `mass` changes.
    fn update_node_coeffs(&mut self) {
        for i in 0..self.n {
            let m = self.mass[i];
            self.dt_over_m[i] = if self.fixed[i] { 0.0 } else { self.dt / m };
            let mut rate = self.drag[i] / m;
            if i == self.spider_node {
                rate += self.p.hub_damp;
            }
            self.decay[i] = (-rate * self.dt).exp();
        }
    }

    /// Solve for static equilibrium under gravity (spider and any attached
    /// body) by dynamic relaxation: unit time step, fictitious nodal masses
    /// matched to nodal stiffness, light viscosity, and a restart from rest
    /// whenever the motion turns uphill. Physical time stepping cannot do this: the spider's sag takes
    /// ~1 s to develop, and until it has, every leg reads the sag instead
    /// of the source. Returns the largest residual force [N].
    pub fn relax(&mut self) -> f64 {
        let mut inv_m = vec![0.0; self.n];
        for s in self.springs.iter_mut() {
            s.glue_force = 0.0;
        }
        let mut vel = vec![[0.0f64; 3]; self.n];
        let mut residual = f64::MAX;
        for _ in 0..40_000 {
            let mut force = std::mem::take(&mut self.force_buf);
            force.fill([0.0; 3]);
            inv_m.fill(0.0);
            for s in self.springs.iter().filter(|s| s.alive) {
                let (pa, pb) = (self.pos[s.a], self.pos[s.b]);
                let d = [pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]];
                let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-12);
                let t = s.elastic_tension(len) / len;
                for c in 0..3 {
                    force[s.a][c] += t * d[c];
                    force[s.b][c] -= t * d[c];
                }
                // stability needs M > sum(k_tangent) / 2 at every node
                let e = len / s.rest - 1.0;
                let k = s.k * (1.0 + 3.0 * s.beta() * e * e);
                inv_m[s.a] += k;
                inv_m[s.b] += k;
            }
            for i in 0..self.n {
                inv_m[i] = if self.fixed[i] || inv_m[i] <= 0.0 { 0.0 } else { 0.4 / inv_m[i] };
            }
            self.add_weight(&mut force);
            residual = 0.0;
            let mut power = 0.0;
            for i in (0..self.n).filter(|&i| inv_m[i] > 0.0) {
                for c in 0..3 {
                    residual = f64::max(residual, force[i][c].abs());
                    power += force[i][c] * vel[i][c];
                }
            }
            if residual < 1e-11 {
                self.force_buf = force;
                break;
            }
            // moving uphill: restart from rest
            let keep = if power < 0.0 { 0.0 } else { 0.997 };
            for i in (0..self.n).filter(|&i| inv_m[i] > 0.0) {
                for c in 0..3 {
                    vel[i][c] = keep * vel[i][c] + force[i][c] * inv_m[i];
                    self.pos[i][c] += vel[i][c];
                }
            }
            self.force_buf = force;
        }
        self.vel.fill([0.0; 3]);
        self.reset_sensors();
        residual
    }

    fn add_weight(&self, force: &mut [[f64; 3]]) {
        if self.p.gravity {
            force[self.spider_node][1] -= G * self.p.spider_mass;
            if self.source.mass > 0.0 {
                for &(i, w) in &self.src_nodes {
                    force[i][1] -= G * self.source.mass * w;
                }
            }
        }
    }

    /// Re-reference the sensors to the current shape: spring tensions, the
    /// high-pass baselines, envelopes and signal history.
    fn reset_sensors(&mut self) {
        for s in &mut self.springs {
            s.tension = if s.alive {
                s.elastic_tension(dist(&self.pos[s.a], &self.pos[s.b])) + s.glue_force
            } else {
                0.0
            };
        }
        for leg in 0..8 {
            let sp = &self.springs[self.leg_spring[leg]];
            self.mean_long[leg] = sp.tension - sp.t0;
            let node = self.trans_node[leg];
            self.mean_trans[leg] = self.pos[node][2] - self.home[node][2];
        }
        self.leg_long = [0.0; 8];
        self.leg_trans = [0.0; 8];
        self.env_long = [0.0; 8];
        self.env_trans = [0.0; 8];
        self.acc_long = [0.0; 8];
        self.acc_trans = [0.0; 8];
        self.acc_n = 0;
        self.env_time = 0.0;
        self.hist_n = 0;
        self.hist_acc = 0.0;
    }

    /// Restore the intact, resting web (keeps the source attached).
    pub fn reset(&mut self) {
        self.heal();
        self.reset_hunt();
        self.pos = self.home.clone();
        self.vel.fill([0.0; 3]);
        self.time = 0.0;
        self.t_debt = 0.0;
        self.src_t0 = 0.0;
        self.rain_timer = 0.0;
        self.drop = (0, f64::MAX);
        self.reset_sensors();
    }

    /// Bilinear weights of (x, y) on the polar node grid. (Taking the four
    /// nearest nodes instead can put all four on one radial, which rotates
    /// the effective source by up to half a sector.)
    fn attach_nodes(&self, x: f64, y: f64) -> Vec<(usize, f64)> {
        let p = &self.p;
        let r = (x * x + y * y).sqrt();
        let last = p.rings - 2; // capture edge
        let ring = (0..last).rev().find(|&i| p.ring_radius(i) <= r).unwrap_or(0);
        let (r0, r1) = (p.ring_radius(ring), p.ring_radius(ring + 1));
        let u = ((r - r0) / (r1 - r0)).clamp(0.0, 1.0);
        let mut out = Vec::with_capacity(4);
        for (rg, wr) in [(ring, 1.0 - u), (ring + 1, u)] {
            let sector = 2.0 * PI / p.radials as f64;
            let s = ((y.atan2(x) - p.node_angle(rg, 0)) / sector).rem_euclid(p.radials as f64);
            let (k, v) = (s.floor() as usize, s.fract());
            for (rad, wa) in [(k, 1.0 - v), (k + 1, v)] {
                if wr * wa > 1e-9 {
                    out.push((self.node_idx(rg, rad), wr * wa));
                }
            }
        }
        out
    }

    /// Attach (or move) the source; adds its mass to nearby nodes and
    /// optionally applies the impact velocity. The position is clamped to
    /// the capture area. A new or moved body starts a fresh escape clock.
    pub fn set_source(&mut self, mut src: Source) {
        if !src.kind.is_body() {
            src.mass = 0.0; // a touch, air or droplets add no attached mass
        }
        let r = (src.x * src.x + src.y * src.y).sqrt();
        let rc = r.clamp(self.p.hub_radius, self.p.radius);
        if r < 1e-9 {
            (src.x, src.y) = (rc, 0.0);
        } else {
            src.x *= rc / r;
            src.y *= rc / r;
        }
        let moved = (src.x - self.source.x).hypot(src.y - self.source.y) > 1e-6;
        let changed = src.kind != self.source.kind;
        if src.kind != SourceKind::None && (self.escaped || moved || changed) {
            self.escaped = false;
            self.escape_progress = 0.0;
        }
        if moved || changed || src.impact_v != 0.0 || src.kind == SourceKind::Pluck {
            self.src_t0 = self.time;
        }
        self.mass.copy_from_slice(&self.base_mass); // detach old mass
        self.source = src;
        self.src_nodes.clear();
        if src.kind.is_body() || src.kind == SourceKind::Pluck {
            self.src_nodes = self.attach_nodes(src.x, src.y);
            for &(i, w) in &self.src_nodes {
                self.mass[i] += src.mass * w;
                // inelastic landing: the thread is swept up by the body
                self.vel[i][2] += src.impact_v * src.mass * w / self.mass[i];
            }
        }
        self.update_node_coeffs();
    }

    /// Attach a source and let the web carry its weight before anything
    /// moves: the repeatable starting point for every experiment.
    pub fn set_source_settled(&mut self, src: Source) {
        self.set_source(src);
        self.relax();
    }

    /// Cut every radial segment of the radial nearest `angle` beyond the
    /// sensor ring (damage experiment). Returns the radial index cut.
    pub fn cut_radial(&mut self, angle: f64) -> usize {
        // match the angle where most of the thread is, not at the hub
        let best = nearest_radial(&self.p, self.p.rings / 2, angle);
        let beyond = self.p.sensor_ring() as i32;
        for s in &mut self.springs {
            if s.radial_idx == best as i32 && s.ring_idx >= beyond && s.alive {
                s.alive = false;
                s.tension = 0.0;
            }
        }
        best
    }

    pub fn heal(&mut self) {
        for s in &mut self.springs {
            s.alive = true;
            s.glue_force = 0.0;
        }
        self.broken_count = 0;
        self.escape_progress = 0.0;
        self.escaped = false;
        self.damage.fill(0.0);
    }

    /// Use this template library and estimator mode.
    pub fn set_library(&mut self, lib: &Library) {
        self.templates.clone_from(&lib.templates);
        self.estimator_mode = lib.mode;
    }

    /// Reseed stochastic sources (rain) for reproducible experiments.
    pub fn reseed(&mut self, seed: u64) {
        self.rng = seed | 1;
    }

    fn source_force(&self, t: f64) -> [f64; 3] {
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
            SourceKind::Mate => {
                // an attached male tugs the thread once per period
                let since = (t - self.src_t0) % (1.0 / s.freq.max(0.5));
                [0.0, 0.0, s.force * half_sine(since, 8.0e-3)]
            }
            SourceKind::Pluck => [0.0, 0.0, s.force * half_sine(t - self.src_t0, 0.5e-3)],
            _ => [0.0; 3],
        }
    }

    /// Advance physics by `duration` seconds of simulated time.
    pub fn advance(&mut self, duration: f64) {
        // carry the fractional step over, so simulated time never drifts
        self.t_debt += duration;
        let steps = (self.t_debt / self.dt).floor();
        self.t_debt -= steps * self.dt;
        for _ in 0..steps as usize {
            self.step_raw();
        }
        self.update_sensors(duration);
        self.update_escape(duration);
        self.update_hunt(duration);
    }

    /// Prey escape: struggle work plus broken capture threads near the prey
    /// loosen the attachment; at progress 1 the prey tears free.
    fn update_escape(&mut self, duration: f64) {
        if self.escaped
            || !matches!(self.source.kind, SourceKind::Prey | SourceKind::Buzz)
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

    // ------------------------------------------------------------ hunt game

    /// Start a turn-and-run hunt (D15). The spider listens, turns toward
    /// the ESTIMATED direction and runs to the ESTIMATED point. It never
    /// reads the true source position to decide anything; ground truth is
    /// used only at the end to score grab vs miss. The prey escape
    /// progress is the timer: if it reaches 1 first, the hunt fails.
    /// Returns false if there is no point source to hunt.
    pub fn start_hunt(&mut self) -> bool {
        if !self.source.kind.is_body() {
            return false;
        }
        let (sx, sy) = (self.home[self.spider_node][0], self.home[self.spider_node][1]);
        self.hunt = Hunt {
            state: 1,
            x: sx,
            y: sy,
            heading: if self.p.signal_thread { PI } else { -PI / 2.0 },
            attempts: self.hunt.attempts + 1,
            successes: self.hunt.successes,
            ..Hunt::default()
        };
        true
    }

    pub fn reset_hunt(&mut self) {
        let (attempts, successes) = (self.hunt.attempts, self.hunt.successes);
        self.hunt = Hunt {
            x: self.home[self.spider_node][0],
            y: self.home[self.spider_node][1],
            attempts,
            successes,
            ..Hunt::default()
        };
    }

    fn update_hunt(&mut self, dt: f64) {
        if self.hunt.state == 0 || self.hunt.state >= 4 {
            return;
        }
        self.hunt.timer += dt;
        if self.escaped {
            self.hunt.state = 5;
            self.hunt.outcome = 3;
            return;
        }
        if self.hunt.timer > 4.0 {
            self.hunt.state = 5;
            self.hunt.outcome = 2;
            return;
        }
        match self.hunt.state {
            1 => {
                // listen: integrate the estimator output only
                let (theta, r, conf, _) = self.estimate();
                let w = conf.max(0.02);
                self.hunt.acc_sx += w * theta.cos();
                self.hunt.acc_sy += w * theta.sin();
                self.hunt.acc_sr += w * r;
                self.hunt.acc_sw += w;
                self.hunt.acc_conf += conf * dt;
                if self.hunt.timer >= 0.18 {
                    self.hunt.target_theta =
                        self.hunt.acc_sy.atan2(self.hunt.acc_sx);
                    self.hunt.target_r = (self.hunt.acc_sr
                        / self.hunt.acc_sw.max(1e-12))
                        .clamp(0.02, self.p.radius * 1.05);
                    self.hunt.conf = self.hunt.acc_conf / self.hunt.timer;
                    self.hunt.state = 2;
                }
            }
            2 => {
                // turn toward the estimated point at finite turn speed
                let tx = self.hunt.target_r * self.hunt.target_theta.cos();
                let ty = self.hunt.target_r * self.hunt.target_theta.sin();
                let desired = (ty - self.hunt.y).atan2(tx - self.hunt.x);
                let diff = (desired - self.hunt.heading + PI).rem_euclid(2.0 * PI) - PI;
                let rate = 6.0; // rad/s
                if diff.abs() <= rate * dt {
                    self.hunt.heading = desired;
                    self.hunt.state = 3;
                } else {
                    self.hunt.heading += diff.signum() * rate * dt;
                }
            }
            3 => {
                // run to the estimated point at finite speed
                let tx = self.hunt.target_r * self.hunt.target_theta.cos();
                let ty = self.hunt.target_r * self.hunt.target_theta.sin();
                let dx = tx - self.hunt.x;
                let dy = ty - self.hunt.y;
                let dist = (dx * dx + dy * dy).sqrt();
                let speed = 0.35; // m/s
                let step = speed * dt;
                if dist <= step {
                    self.hunt.x = tx;
                    self.hunt.y = ty;
                } else {
                    self.hunt.x += dx / dist * step;
                    self.hunt.y += dy / dist * step;
                }
                // scoring only: did the spider reach the true prey?
                let grab_r = 0.030;
                let pd = ((self.hunt.x - self.source.x).powi(2)
                    + (self.hunt.y - self.source.y).powi(2))
                .sqrt();
                if pd <= grab_r {
                    self.hunt.state = 4;
                    self.hunt.outcome = 1;
                    self.hunt.successes += 1;
                    // captured: prey stops struggling
                    let mut src = self.source;
                    src.kind = SourceKind::None;
                    src.mass = 0.0;
                    self.set_source(src);
                } else if dist <= step {
                    self.hunt.state = 5;
                    self.hunt.outcome = 2;
                }
            }
            _ => {}
        }
    }

    // -------------------------------------------------------- classification

    /// Most recent 512 ms (or less) of the most strongly shaken leg:
    /// (transverse [um], delta-tension [uN]) at 1 kHz, oldest first. The
    /// strongest leg, because a fixed one can sit in a node of the pattern;
    /// 512 ms, because older history still holds the placement transient.
    pub fn strongest_leg_signal(&self) -> (Vec<f64>, Vec<f64>) {
        let cap = self.leg_hist.len();
        let m = self.hist_n.min(FFT_N);
        let idx = |i: usize| (self.hist_n - m + i) % cap;
        let power = |leg: usize| -> f64 {
            (0..m).map(|i| self.trans_hist[idx(i)][leg].powi(2)).sum()
        };
        let best = (0..8).max_by(|&a, &b| power(a).total_cmp(&power(b))).unwrap_or(0);
        (
            (0..m).map(|i| self.trans_hist[idx(i)][best]).collect(),
            (0..m).map(|i| self.leg_hist[idx(i)][best]).collect(),
        )
    }

    /// Copy the last `len` samples of all legs into `out`: 8 x len
    /// transverse [um], then 8 x len delta-tension [uN], oldest first,
    /// zero-padded at the front. Returns the number of valid samples.
    pub fn copy_history(&self, len: usize, out: &mut [f64]) -> usize {
        let cap = self.leg_hist.len();
        let m = self.hist_n.min(cap).min(len);
        out[..16 * len].fill(0.0);
        for i in 0..m {
            let k = (self.hist_n - m + i) % cap;
            for leg in 0..8 {
                out[leg * len + len - m + i] = self.trans_hist[k][leg];
                out[(8 + leg) * len + len - m + i] = self.leg_hist[k][leg];
            }
        }
        m
    }

    /// Classify the current leg signal (D17): interpretable spectral /
    /// envelope features of the leg-tension history + rule-based decision.
    pub fn classify(&self) -> Classification {
        let (x, xl) = self.strongest_leg_signal();
        let mean8 = |a: &[f64; 8]| a.iter().map(|v| v.sqrt()).sum::<f64>() / 8.0 * 1e6;
        classify_signal(&x, &xl, mean8(&self.env_long), mean8(&self.env_trans))
    }

    fn step_raw(&mut self) {
        let dt = self.dt;
        let t = self.time;
        let mut force = std::mem::take(&mut self.force_buf);
        force.fill([0.0; 3]);

        let failure_on = self.p.failure;
        // glue Maxwell arm: dg/dt = k_g * extension_rate - g / tau, stepped
        // with the exact exponential for a constant rate over dt
        let glue_decay = (-dt / GLUE_TAU).exp();
        let glue_gain = if self.p.glue { GLUE_K * GLUE_TAU * (1.0 - glue_decay) } else { 0.0 };
        let mut newly_broken = 0usize;
        let (pos, vel) = (&self.pos[..], &self.vel[..]);
        let f_buf = &mut force[..];
        assert!(pos.len() == self.n && vel.len() == self.n && f_buf.len() == self.n);
        for (s, damage) in self.springs.iter_mut().zip(self.damage.iter_mut()) {
            if !s.alive {
                continue;
            }
            // SAFETY: Sim::new only creates springs between nodes < n, the
            // endpoints never change, and the lengths are asserted above.
            let (pa, pb, va, vb) = unsafe {
                (pos.get_unchecked(s.a), pos.get_unchecked(s.b),
                 vel.get_unchecked(s.a), vel.get_unchecked(s.b))
            };
            let (dx, dy, dz) = (pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]);
            let len = (dx * dx + dy * dy + dz * dz + 1e-30).sqrt();
            let inv = 1.0 / len;
            // axial extension rate
            let rate = ((vb[0] - va[0]) * dx + (vb[1] - va[1]) * dy + (vb[2] - va[2]) * dz) * inv;
            let mut tension = s.elastic_tension(len);
            if failure_on && len > s.len_fatigue {
                // fatigue: strain well above the resting value accumulates
                // damage (a struggling prey saws through the capture
                // spiral); past the breaking strain the thread snaps
                let strain = len / s.rest - 1.0;
                let e_fatigue = s.len_fatigue / s.rest - 1.0;
                let e_break = s.breaking_strain();
                let over = (strain - e_fatigue) / (e_break - e_fatigue).max(0.05);
                *damage += dt * 1.5 * over * over;
                if strain > e_break || *damage >= 1.0 {
                    s.alive = false;
                    s.tension = 0.0;
                    s.glue_force = 0.0;
                    newly_broken += 1;
                    continue;
                }
            }
            if s.kind == SpringKind::Spiral {
                // update first: `rate` is the motion that led to this
                // position. Applying last step's arm force instead lags the
                // velocity and pumps energy into the light inner nodes.
                s.glue_force = s.glue_force * glue_decay + s.k * glue_gain * rate;
                tension += s.glue_force;
            }
            // a thread can pull but never push: slack silk goes limp
            s.tension = tension.max(0.0);
            if len > s.rest || tension > 0.0 {
                let f = (tension + s.damp * rate).max(0.0) * inv;
                let (fx, fy, fz) = (f * dx, f * dy, f * dz);
                // SAFETY: as above
                unsafe {
                    let fa = f_buf.get_unchecked_mut(s.a);
                    fa[0] += fx; fa[1] += fy; fa[2] += fz;
                    let fb = f_buf.get_unchecked_mut(s.b);
                    fb[0] -= fx; fb[1] -= fy; fb[2] -= fz;
                }
            }
        }

        // source forcing
        match self.source.kind {
            SourceKind::None => {}
            SourceKind::Rain => {
                // a ~0.2 mm drizzle drop: 1-3 nN s of momentum handed over
                // in about a millisecond, mostly downward
                self.rain_timer -= dt;
                if self.rain_timer <= 0.0 {
                    self.rain_timer = 0.01 + 0.05 * xorshift(&mut self.rng);
                    let nodes = (self.p.rings - 1) * self.p.radials; // free ones
                    let i = 1 + (xorshift(&mut self.rng) * nodes as f64) as usize;
                    self.drop = (i, t);
                    self.drop_j = (1.0 + 2.0 * xorshift(&mut self.rng)) * 1.0e-9;
                }
                const T_DROP: f64 = 1.0e-3;
                let (i, t0) = self.drop;
                let f = self.drop_j * 0.5 * PI / T_DROP * half_sine(t - t0, T_DROP);
                force[i][1] -= 0.8 * f;
                force[i][2] -= 0.6 * f;
            }
            SourceKind::Wind => {
                // fluctuating air velocity normal to the web pulls on each
                // thread through the same drag that damps its motion
                let gust = 0.6 + 0.4 * (2.0 * PI * 0.23 * t + self.wind_phase[0]).sin();
                let u = self.source.force * 1.0e3 * gust;
                let w = 2.0 * PI * t;
                for i in 1..=(self.p.rings - 1) * self.p.radials {
                    let ph = 14.0 * self.home[i][0] + 9.0 * self.home[i][1];
                    let v = (1.3 * w + ph + self.wind_phase[1]).sin()
                        + 0.6 * (3.1 * w + 1.7 * ph).sin()
                        + 0.3 * (7.0 * w + 3.1 * ph).sin();
                    force[i][2] += u * v * self.drag[i];
                }
            }
            _ => {
                let f = self.source_force(t);
                for &(i, w) in &self.src_nodes {
                    for c in 0..3 {
                        force[i][c] += f[c] * w;
                    }
                }
            }
        }
        self.add_weight(&mut force);

        // semi-implicit Euler; aerodynamic / grip damping integrated exactly
        for ((((pos, vel), f), &k), &decay) in self.pos.iter_mut()
            .zip(&mut self.vel)
            .zip(&force)
            .zip(&self.dt_over_m)
            .zip(&self.decay)
        {
            if k == 0.0 {
                continue;
            }
            for c in 0..3 {
                vel[c] = vel[c] * decay + f[c] * k;
                pos[c] += vel[c] * dt;
            }
        }
        self.broken_count += newly_broken;
        self.force_buf = force;
        self.time += dt;
        self.step_count += 1;
        // sample leg sensors ~every 80 us for AC envelopes
        let sample_every = ((8.0e-5 / dt).round() as u64).max(1);
        if self.step_count % sample_every == 0 {
            self.sample_sensors(dt * sample_every as f64);
        }

        // leg-signal history at 1 kHz (keep the remainder: resetting to
        // zero would stretch the sampling interval and shift every spectrum)
        self.hist_acc += dt;
        if self.hist_acc >= 0.001 {
            self.hist_acc -= 0.001;
            let idx = self.hist_n % self.leg_hist.len();
            for leg in 0..8 {
                let sp = &self.springs[self.leg_spring[leg]];
                self.leg_hist[idx][leg] = (sp.tension - sp.t0 - self.mean_long[leg]) * 1e6;
                let node = self.trans_node[leg];
                self.trans_hist[idx][leg] =
                    (self.pos[node][2] - self.home[node][2] - self.mean_trans[leg]) * 1e6;
            }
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
        self.env_time += duration;
        if self.acc_n == 0 {
            return; // sub-sample-length call: fold it into the next update
        }
        let tau = 0.035;
        let a = 1.0 - (-self.env_time / tau).exp();
        self.env_time = 0.0;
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
        let chunks = (duration / chunk - 1e-6).ceil().max(1.0);
        for _ in 0..chunks as usize {
            self.advance(duration / chunks);
        }
    }

    // ------------------------------------------------------------ estimator

    /// Dipole fit of an 8-leg amplitude pattern: a_i ~ A0 + Ac cos + As sin.
    /// Returns (direction, dipole / mean). A pattern concentrated on one or
    /// two legs exceeds 1.
    fn dipole(&self, a: &[f64; 8]) -> (f64, f64) {
        let mut m = [[0.0; 3]; 3];
        let mut v = [0.0; 3];
        for leg in 0..8 {
            let basis = [1.0, self.sensor_angle[leg].cos(), self.sensor_angle[leg].sin()];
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
        let conf = if a0 > 1e-15 { dipole / a0 } else { 0.0 };
        (as_.atan2(ac), conf)
    }

    /// Where the spider thinks the source is: (theta [rad], r [m],
    /// confidence 0..1, transverse contrast), from the leg envelopes alone.
    ///
    /// Direction compares amplitudes between legs. Both of Mortimer et
    /// al.'s (2019) amplitude patterns point at the prey, but unequally:
    /// the transverse dipole has a tight error distribution, while the
    /// longitudinal one is sharp when the prey sits on a radial a leg holds
    /// and can be far off between legs, so it gets a small weight. Distance
    /// uses their other cue, the contrast of transverse amplitude between
    /// legs, which falls with distance and does not depend on how hard the
    /// prey struggles.
    pub fn estimate(&self) -> (f64, f64, f64, f64) {
        const W_LONG: f64 = 0.2;
        const W_DIPOLE: f64 = 0.5;
        let (th_l, conf_l, th_t, conf_t, contrast) = self.cues();
        let (wl, wt) = (W_LONG * conf_l, conf_t);
        let sx = wl * th_l.cos() + wt * th_t.cos();
        let sy = wl * th_l.sin() + wt * th_t.sin();
        let theta_d = sy.atan2(sx);
        let conf_d = if wl + wt > 1e-9 { sx.hypot(sy) / (wl + wt) * conf_t } else { 0.0 };
        // Signal-thread sensors are identical by construction: there is no
        // pattern, and templates measured on the hub would invent one.
        if self.p.signal_thread || conf_t < 1e-6 {
            return (theta_d, 0.6 * self.p.radius, 0.0, contrast);
        }
        let r_d = self.contrast_to_r(contrast, theta_d);
        if self.estimator_mode == 0 || self.templates.is_empty() {
            return (theta_d, r_d, conf_d, contrast);
        }
        let (theta_m, r_m, conf_m) = self.estimate_template();
        if self.estimator_mode == 1 {
            return (theta_m, r_m, conf_m, contrast);
        }
        let wd = W_DIPOLE * conf_d;
        let fx = wd * theta_d.cos() + conf_m * theta_m.cos();
        let fy = wd * theta_d.sin() + conf_m * theta_m.sin();
        let agreement = fx.hypot(fy) / (wd + conf_m).max(1e-12);
        let r = (wd * r_d + conf_m * r_m) / (wd + conf_m).max(1e-12);
        (fy.atan2(fx), r, conf_m * agreement, contrast)
    }

    /// Current leg-amplitude pattern (log scale) for template matching.
    pub fn pattern(&self) -> [f64; 16] {
        pattern_from(&self.env_long.map(f64::sqrt), &self.env_trans.map(f64::sqrt))
    }

    /// Soft nearest-neighbour match against the measured library:
    /// (theta, r, confidence). It captures the web's anisotropy, which a
    /// two-parameter dipole cannot, but only holds for the web (and roughly
    /// the kind of prey) the library was measured with.
    pub fn estimate_template(&self) -> (f64, f64, f64) {
        const SOFTNESS: f64 = 0.10;
        let pat = self.pattern();
        let dists: Vec<f64> = self.templates.iter()
            .map(|t| pattern_distance(&pat, &t.pattern))
            .collect();
        let best = dists.iter().copied().fold(f64::MAX, f64::min);
        let (mut sx, mut sy, mut sr, mut sw) = (0.0, 0.0, 0.0, 0.0);
        for (t, d) in self.templates.iter().zip(&dists) {
            let w = (-(d - best) / SOFTNESS).exp();
            sx += w * t.theta.cos();
            sy += w * t.theta.sin();
            sr += w * t.r;
            sw += w;
        }
        (sy.atan2(sx), sr / sw.max(1e-12) * self.p.radius, (-best / 0.5).exp())
    }

    /// Raw cues: (theta_long, conf_long, theta_trans, conf_trans, contrast).
    /// Confidence is dipole / mean, capped at 1; contrast is the largest
    /// transverse leg amplitude over the legs' geometric mean.
    pub fn cues(&self) -> (f64, f64, f64, f64, f64) {
        let a_l = self.env_long.map(f64::sqrt);
        let a_t = self.env_trans.map(f64::sqrt);
        let (th_l, conf_l) = self.dipole(&a_l);
        let (th_t, conf_t) = self.dipole(&a_t);
        (th_l, conf_l.min(1.0), th_t, conf_t.min(1.0), contrast_of(&pattern_from(&a_l, &a_t)))
    }

    /// Invert transverse contrast to distance with the library's own
    /// contrast-distance curves, interpolated between directions. Measured
    /// curves wiggle, so each is first projected onto the closest
    /// non-increasing one; the inverse is then single-valued.
    fn contrast_to_r(&self, contrast: f64, theta: f64) -> f64 {
        let nr = TEMPLATE_R.len();
        if self.templates.len() != nr * TEMPLATE_DIRS || contrast <= 0.0 {
            return 0.6 * self.p.radius;
        }
        let k = theta.rem_euclid(2.0 * PI) / (2.0 * PI) * TEMPLATE_DIRS as f64;
        let (k0, u) = (k.floor() as usize % TEMPLATE_DIRS, k.fract());
        let k1 = (k0 + 1) % TEMPLATE_DIRS;
        let curve: Vec<(f64, f64)> = (0..nr)
            .map(|i| {
                let row = &self.templates[i * TEMPLATE_DIRS..];
                let q = |k: usize| contrast_of(&row[k].pattern).ln();
                (row[k0].r, (1.0 - u) * q(k0) + u * q(k1))
            })
            .collect();
        let c = non_increasing(&curve);
        let q = contrast.ln();
        let r = if q >= c[0].1 {
            c[0].0
        } else {
            c.windows(2)
                .find(|w| q >= w[1].1)
                .map_or(c[nr - 1].0, |w| {
                    let ((r0, q0), (r1, q1)) = (w[0], w[1]);
                    let f = if q0 - q1 > 1e-12 { (q0 - q) / (q0 - q1) } else { 0.5 };
                    r0 + f * (r1 - r0)
                })
        };
        r * self.p.radius
    }

    /// Total mechanical energy: kinetic, elastic (including the strain-
    /// stiffening term), glue arm and gravitational relative to rest.
    pub fn energy(&self) -> f64 {
        let mut e = 0.0;
        for i in 0..self.n {
            let v = &self.vel[i];
            e += 0.5 * self.mass[i] * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        }
        for s in self.springs.iter().filter(|s| s.alive) {
            e += s.elastic_energy(dist(&self.pos[s.a], &self.pos[s.b]));
            e += s.glue_force * s.glue_force / (2.0 * GLUE_K * s.k);
        }
        if self.p.gravity {
            let h = |i: usize| self.pos[i][1] - self.home[i][1];
            e += G * self.p.spider_mass * h(self.spider_node);
            for &(i, w) in &self.src_nodes {
                e += G * self.source.mass * w * h(i);
            }
        }
        e
    }

    /// Radial segments that currently carry no tension.
    pub fn slack_radials(&self) -> usize {
        self.springs.iter()
            .filter(|s| s.alive && s.kind == SpringKind::Radial && s.tension <= 0.0)
            .count()
    }

    pub fn max_z(&self) -> f64 {
        self.pos.iter().map(|p| p[2].abs()).fold(0.0, f64::max)
    }
}

fn dist(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

// ---------------------------------------------------- template library

/// Library grid: distances (r / R) x evenly spaced directions.
pub const TEMPLATE_R: [f64; 4] = [0.28, 0.50, 0.72, 0.92];
pub const TEMPLATE_DIRS: usize = 24;

/// The struggling prey the library and the localisation tests use.
pub fn standard_prey(r: f64, theta: f64) -> Source {
    Source {
        kind: SourceKind::Prey,
        x: r * theta.cos(),
        y: r * theta.sin(),
        ..Source::default()
    }
}

/// A web carrying a standard prey at (r, theta), signal established.
fn sim_with_prey(p: &Params, r: f64, theta: f64) -> Sim {
    let mut sim = Sim::new(p.clone());
    sim.set_source_settled(standard_prey(r, theta));
    sim.advance_sampled(0.10);
    sim
}

pub fn pattern_from(el: &[f64; 8], et: &[f64; 8]) -> [f64; 16] {
    let mut pat = [0.0; 16];
    for leg in 0..8 {
        pat[leg] = (el[leg] + 1e-10).log10();
        pat[8 + leg] = (et[leg] + 1e-10).log10();
    }
    pat
}

/// Pattern distance. Each group is mean-centred, so source strength cancels.
/// Longitudinal amplitudes jump a hundredfold with small changes of prey
/// mass or frequency; they get a small weight.
pub fn pattern_distance(a: &[f64; 16], b: &[f64; 16]) -> f64 {
    let group = |o: usize| {
        let mean = (0..8).map(|i| a[o + i] - b[o + i]).sum::<f64>() / 8.0;
        (0..8).map(|i| (a[o + i] - b[o + i] - mean).powi(2)).sum::<f64>()
    };
    0.05 * group(0) + group(8)
}

/// Measure one template: standard prey at (r, theta) on a fresh web, RMS
/// leg amplitudes over 0.12 s.
pub fn template_cell(p: &Params, r: f64, theta: f64) -> Template {
    let mut sim = sim_with_prey(p, r, theta);
    let (mut el, mut et) = ([0.0; 8], [0.0; 8]);
    for _ in 0..12 {
        sim.advance_sampled(0.01);
        for leg in 0..8 {
            el[leg] += sim.env_long[leg] / 12.0;
            et[leg] += sim.env_trans[leg] / 12.0;
        }
    }
    let pattern = pattern_from(&el.map(f64::sqrt), &et.map(f64::sqrt));
    Template { theta, r: r / p.radius, pattern }
}

/// Library positions as (r / R, theta), in storage order.
pub fn template_grid() -> Vec<(f64, f64)> {
    TEMPLATE_R.iter()
        .flat_map(|&rf| (0..TEMPLATE_DIRS)
            .map(move |k| (rf, 2.0 * PI * k as f64 / TEMPLATE_DIRS as f64)))
        .collect()
}

/// Measure the full library for one web.
pub fn build_templates(p: &Params) -> Vec<Template> {
    par_map(&template_grid(), |&(rf, theta)| template_cell(p, rf * p.radius, theta))
}

/// Order-preserving parallel map over independent simulations. Plain
/// sequential map on WASM, where the page runs its own workers.
pub fn par_map<T: Sync, U: Send>(items: &[T], f: impl Fn(&T) -> U + Sync) -> Vec<U> {
    let threads = if cfg!(target_arch = "wasm32") {
        1
    } else {
        std::thread::available_parallelism().map_or(1, |n| n.get()).min(items.len())
    };
    if threads <= 1 {
        return items.iter().map(f).collect();
    }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let mut out: Vec<(usize, U)> = std::thread::scope(|scope| {
        let workers: Vec<_> = (0..threads)
            .map(|_| scope.spawn(|| {
                let mut mine = Vec::new();
                loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    match items.get(i) {
                        Some(item) => mine.push((i, f(item))),
                        None => return mine,
                    }
                }
            }))
            .collect();
        workers.into_iter().flat_map(|w| w.join().unwrap()).collect()
    });
    out.sort_by_key(|e| e.0);
    out.into_iter().map(|e| e.1).collect()
}

// --------------------------------------------------------- localisation

/// What the spider knows about its web when it interprets a signal.
#[derive(Clone)]
pub struct Library {
    pub templates: Vec<Template>,
    pub mode: u8, // 0 dipole, 1 template, 2 fused
}

impl Default for Library {
    fn default() -> Self {
        Library { templates: default_templates(), mode: 2 }
    }
}

impl Library {
    pub fn with_mode(&self, mode: u8) -> Library {
        Library { mode, ..self.clone() }
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Localisation {
    pub dir_err_deg: f64,
    pub dist_err_m: f64,
    pub theta: f64,
    pub r: f64,
}

/// Localise a standard prey at (r, theta) with each library in turn.
pub fn localize_test(p: &Params, libs: &[Library], r: f64, theta: f64) -> Vec<Localisation> {
    localize_source(p, libs, standard_prey(r, theta), r, theta)
}

/// Localise `src`, placed at (r, theta), with each library in turn, from
/// one simulation. Estimates are confidence-weighted over 0.15 s, as the
/// spider (and the UI smoothing) does: single-instant estimates jump with
/// the struggle's burst gating.
pub fn localize_source(
    p: &Params,
    libs: &[Library],
    src: Source,
    r: f64,
    theta: f64,
) -> Vec<Localisation> {
    let mut sim = Sim::new(p.clone());
    sim.set_source_settled(Source { x: r * theta.cos(), y: r * theta.sin(), ..src });
    sim.advance_sampled(0.10);
    let mut acc = vec![[0.0; 4]; libs.len()];
    for _ in 0..15 {
        sim.advance_sampled(0.01);
        for (lib, a) in libs.iter().zip(&mut acc) {
            sim.set_library(lib);
            let (t, re, conf, _) = sim.estimate();
            let w = conf.max(0.02);
            a[0] += w * t.cos();
            a[1] += w * t.sin();
            a[2] += w * re;
            a[3] += w;
        }
    }
    acc.iter()
        .map(|a| {
            let (et, er) = (a[1].atan2(a[0]), a[2] / a[3]);
            Localisation {
                dir_err_deg: ang_diff(et, theta).to_degrees(),
                dist_err_m: (er - r).abs(),
                theta: et,
                r: er,
            }
        })
        .collect()
}

// ------------------------------------------------------------ hunt test

pub struct HuntResult {
    pub success: bool,
    pub outcome: u8,
    pub target_theta: f64,
    pub target_r: f64,
    pub dir_err_deg: f64,
    pub pos_err_mm: f64,
    pub conf: f64,
    pub time_s: f64,
    pub escape_progress: f64,
}

/// One hunt against a standard prey at (r, theta). The spider's decisions
/// come only from estimate(); see Sim::start_hunt.
pub fn hunt_test(p: &Params, r: f64, theta: f64, signal_thread: bool) -> HuntResult {
    let mut pp = p.clone();
    pp.signal_thread = signal_thread;
    if signal_thread {
        pp.free_sector = true;
    }
    let mut sim = sim_with_prey(&pp, r, theta);
    sim.start_hunt();
    let mut t = 0.0;
    while sim.hunt.state < 4 && t < 4.0 {
        sim.advance_sampled(0.01);
        t += 0.01;
    }
    let (tt, tr) = (sim.hunt.target_theta, sim.hunt.target_r);
    let pos_err = (tr * tt.cos() - r * theta.cos()).hypot(tr * tt.sin() - r * theta.sin());
    HuntResult {
        success: sim.hunt.outcome == 1,
        outcome: sim.hunt.outcome,
        target_theta: tt,
        target_r: tr,
        dir_err_deg: ang_diff(tt, theta).to_degrees(),
        pos_err_mm: pos_err * 1000.0,
        conf: sim.hunt.conf,
        time_s: t,
        escape_progress: sim.escape_progress,
    }
}

// ------------------------------------------------------- geometry sweep

pub struct GeometryResult {
    pub radials: usize,
    pub rings: usize,
    pub free_sector: bool,
    pub median_dir_err_deg: f64,
    pub mean_dir_err_deg: f64,
    pub silk_m: f64,
    pub radial_silk_m: f64,
    pub spiral_silk_m: f64,
    pub nodes: usize,
}

/// Total built thread length [m] (all, radial, spiral) — the silk cost.
/// No weighting tricks: a metre of spiral counts the same as a metre of
/// radial in the headline cost; the split is reported alongside.
pub fn silk_lengths(p: &Params) -> (f64, f64, f64) {
    let sim = Sim::new(p.clone());
    let (mut rad, mut spi) = (0.0, 0.0);
    for sp in &sim.springs {
        match sp.kind {
            SpringKind::Radial => rad += sp.built,
            SpringKind::Spiral => spi += sp.built,
        }
    }
    (rad + spi, rad, spi)
}

/// Score one web geometry: median dipole direction error over a coarse
/// 8-position grid (2 radii x 4 angles) vs total silk length (D16).
/// Dipole mode is used for every geometry, including the default, so the
/// comparison is not rigged by the shipped template library.
pub fn geometry_cell(
    base: &Params,
    radials: usize,
    rings: usize,
    free_sector: bool,
) -> GeometryResult {
    let mut p = base.clone();
    p.radials = radials;
    p.rings = rings;
    p.free_sector = free_sector;
    p.signal_thread = false;
    let lib = [Library { templates: Vec::new(), mode: 0 }];
    let mut errs = Vec::new();
    for &rf in &[0.5, 0.85] {
        for &deg in &[20.0f64, 110.0, 200.0, 290.0] {
            errs.push(localize_test(&p, &lib, rf * p.radius, deg.to_radians())[0].dir_err_deg);
        }
    }
    let (silk, radial_silk, spiral_silk) = silk_lengths(&p);
    GeometryResult {
        radials,
        rings,
        free_sector,
        median_dir_err_deg: median(&errs),
        mean_dir_err_deg: errs.iter().sum::<f64>() / errs.len() as f64,
        silk_m: silk,
        radial_silk_m: radial_silk,
        spiral_silk_m: spiral_silk,
        nodes: 1 + rings * radials,
    }
}

/// Pareto front over (silk cost, direction error), both minimised.
pub fn pareto_front(results: &[GeometryResult]) -> Vec<bool> {
    results
        .iter()
        .map(|a| {
            !results.iter().any(|b| {
                b.silk_m <= a.silk_m
                    && b.median_dir_err_deg <= a.median_dir_err_deg
                    && (b.silk_m < a.silk_m
                        || b.median_dir_err_deg < a.median_dir_err_deg)
            })
        })
        .collect()
}

// ------------------------------------------------------------- spectrum

/// Spectrum window: 512 samples at 1 kHz, 1.95 Hz per bin.
pub const FFT_N: usize = 512;
pub const HIST_FS: f64 = 1000.0;
/// Log-spaced display bands.
pub const BANDS: usize = 64;
pub const BAND_LO: f64 = 3.0;
pub const BAND_HI: f64 = 400.0;

/// Hann-windowed amplitude spectrum (bins 0..=FFT_N/2) of the last FFT_N
/// samples, mean removed; a sine of amplitude A peaks at A.
///
/// A full transform rather than a few log-spaced Goertzel probes: at 0.5 s
/// each probe is ~2 Hz wide while probes sat 10-20 Hz apart above 100 Hz,
/// so a steady 150 Hz wing buzz fell between two of them and vanished.
pub fn amplitude_spectrum(x: &[f64]) -> Vec<f64> {
    let x = &x[x.len().saturating_sub(FFT_N)..];
    let n = x.len();
    let mut re = vec![0.0; FFT_N];
    let mut im = vec![0.0; FFT_N];
    if n > 1 {
        let mean = x.iter().sum::<f64>() / n as f64;
        for i in 0..n {
            let w = 0.5 - 0.5 * (2.0 * PI * i as f64 / n as f64).cos();
            re[i] = (x[i] - mean) * w * 4.0 / n as f64;
        }
        fft(&mut re, &mut im);
    }
    (0..=FFT_N / 2).map(|k| re[k].hypot(im[k])).collect()
}

/// In-place radix-2 FFT (length must be a power of two).
fn fft(re: &mut [f64], im: &mut [f64]) {
    let n = re.len();
    let bits = n.trailing_zeros();
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if j > i {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        let half = len / 2;
        for k in 0..half {
            let (s, c) = (-2.0 * PI * k as f64 / len as f64).sin_cos();
            for a in (k..n).step_by(len) {
                let b = a + half;
                let (tr, ti) = (re[b] * c - im[b] * s, re[b] * s + im[b] * c);
                re[b] = re[a] - tr;
                im[b] = im[a] - ti;
                re[a] += tr;
                im[a] += ti;
            }
        }
        len *= 2;
    }
}

/// Centre frequency of display band `b`.
pub fn band_freq(b: usize) -> f64 {
    BAND_LO * (BAND_HI / BAND_LO).powf(b as f64 / (BANDS - 1) as f64)
}

/// Reduce an amplitude spectrum to log-spaced bands, keeping the strongest
/// line in each so that no tone can fall between bands.
pub fn band_spectrum(amp: &[f64]) -> Vec<f64> {
    let df = HIST_FS / FFT_N as f64;
    let half = (BAND_HI / BAND_LO).powf(0.5 / (BANDS - 1) as f64);
    (0..BANDS)
        .map(|b| {
            let f = band_freq(b);
            let (lo, hi) = (f / half / df, f * half / df);
            let at = |q: f64| {
                let i = q as usize;
                amp[i] + (amp[i + 1] - amp[i]) * (q - i as f64)
            };
            (lo.ceil() as usize..=hi.floor() as usize)
                .map(|i| amp[i])
                .fold(at(f / df), f64::max)
        })
        .collect()
}

// --------------------------------------------------------- classification

#[derive(Clone, Copy, Debug, Default)]
pub struct ClassFeatures {
    pub hp_rms_um: f64,     // strongest leg, transverse RMS after high-pass
    pub raw_rms_um: f64,    // same before the high-pass
    pub peak_hz: f64,       // transverse spectrum peak
    pub centroid_hz: f64,   // power-weighted mean frequency
    pub bandwidth_hz: f64,  // power-weighted frequency spread
    pub low_frac: f64,      // power fraction below 15 Hz
    pub high_frac: f64,     // power fraction above 80 Hz
    pub peak_frac: f64,     // power within 2 bins of the peak (narrowband-ness)
    pub burstiness: f64,    // CV of 25 ms window RMS (burst gating / impulses)
    pub crest: f64,         // max |x| / RMS
    pub env_long_un: f64,   // mean leg delta-tension envelope
    pub env_trans_um: f64,  // mean leg transverse envelope
    pub long_peak_hz: f64,  // delta-tension spectrum peak
    pub long_peak_frac: f64,
    pub long_hp_rms_un: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Classification {
    pub kind_id: u8, // 0 silence, 1 prey, 2 buzz, 3 mate, 4 wind, 5 rain
    pub name: &'static str,
    pub confidence: f64, // rule score 0..1, not a calibrated probability
    pub features: ClassFeatures,
}

pub fn class_name(kind_id: u8) -> &'static str {
    match kind_id {
        1 => "prey",
        2 => "buzz",
        3 => "mate",
        4 => "wind",
        5 => "rain",
        _ => "silence",
    }
}

fn detrend(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    let (mut sx, mut sxx, mut sy, mut sxy) = (0.0, 0.0, 0.0, 0.0);
    for (i, &v) in x.iter().enumerate() {
        let t = i as f64;
        sx += t; sxx += t * t; sy += v; sxy += t * v;
    }
    let denom = (n as f64 * sxx - sx * sx).max(1e-12);
    let slope = (n as f64 * sxy - sx * sy) / denom;
    let intercept = (sy - slope * sx) / n.max(1) as f64;
    x.iter().enumerate()
        .map(|(i, &v)| v - intercept - slope * i as f64)
        .collect()
}

/// High-pass by subtracting a 31 ms moving average: removes whole-web drum
/// motion (<~25 Hz) while struggle/buzz/impulse content passes.
fn high_pass(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    let half = 15usize;
    let mut prefix = vec![0.0; n + 1];
    for i in 0..n {
        prefix[i + 1] = prefix[i] + x[i];
    }
    (0..n)
        .map(|i| {
            let lo = i.saturating_sub(half);
            let hi = (i + half + 1).min(n);
            x[i] - (prefix[hi] - prefix[lo]) / (hi - lo) as f64
        })
        .collect()
}

struct SpectrumFeatures {
    peak_hz: f64,
    centroid: f64,
    bandwidth: f64,
    low_frac: f64,
    high_frac: f64,
    peak_frac: f64,
}

fn spectrum_features(x: &[f64]) -> SpectrumFeatures {
    let amp = amplitude_spectrum(x);
    let df = HIST_FS / FFT_N as f64;
    let pw: Vec<f64> = amp.iter().map(|a| a * a).collect();
    let bins = 1..FFT_N / 2;
    let tot = bins.clone().map(|k| pw[k]).sum::<f64>().max(1e-30);
    let pk = bins.clone().max_by(|&a, &b| pw[a].total_cmp(&pw[b])).unwrap_or(1);
    // parabolic interpolation of the peak position
    let (l, c, r) = (amp[pk - 1], amp[pk], amp[pk + 1]);
    let den = l - 2.0 * c + r;
    let shift = if den < 0.0 { (0.5 * (l - r) / den).clamp(-0.5, 0.5) } else { 0.0 };
    let f = |k: usize| k as f64 * df;
    let centroid = bins.clone().map(|k| f(k) * pw[k]).sum::<f64>() / tot;
    let frac = |pred: &dyn Fn(usize) -> bool| {
        bins.clone().filter(|&k| pred(k)).map(|k| pw[k]).sum::<f64>() / tot
    };
    SpectrumFeatures {
        peak_hz: (pk as f64 + shift) * df,
        centroid,
        bandwidth: (bins.clone().map(|k| (f(k) - centroid).powi(2) * pw[k]).sum::<f64>() / tot)
            .sqrt(),
        low_frac: frac(&|k| f(k) < 15.0),
        high_frac: frac(&|k| f(k) > 80.0),
        peak_frac: frac(&|k| k.abs_diff(pk) <= 2),
    }
}

fn rms_of(x: &[f64]) -> f64 {
    if x.is_empty() {
        0.0
    } else {
        (x.iter().map(|v| v * v).sum::<f64>() / x.len() as f64).sqrt()
    }
}

/// Interpretable rule classifier over leg-signal features (D17). Inputs:
/// strongest leg's transverse displacement history [um] and delta-tension
/// history [uN], recent 512 ms at 1 kHz, plus the mean leg envelopes. No
/// ML: every decision is a threshold on a named physical feature, so a
/// wrong answer can be traced to the feature that misled it.
pub fn classify_signal(
    x_trans: &[f64],
    x_long: &[f64],
    env_long_un: f64,
    env_trans_um: f64,
) -> Classification {
    let n = x_trans.len();
    if n < 128 {
        return Classification {
            kind_id: 0, name: "silence", confidence: 0.30,
            features: ClassFeatures::default(),
        };
    }
    let raw = detrend(x_trans);
    let hp = high_pass(&raw);
    let hp_rms = rms_of(&hp);
    let sp = spectrum_features(&hp);
    let hp_long = high_pass(&detrend(x_long));
    let sp_long = spectrum_features(&hp_long);
    // burstiness: coefficient of variation of 25 ms window RMS (high-passed)
    let wrms: Vec<f64> = hp.chunks_exact(25).map(rms_of).collect();
    let wmean = wrms.iter().sum::<f64>() / wrms.len() as f64;
    let wstd = (wrms.iter().map(|v| (v - wmean).powi(2)).sum::<f64>()
        / wrms.len() as f64).sqrt();
    let f = ClassFeatures {
        hp_rms_um: hp_rms,
        raw_rms_um: rms_of(&raw),
        peak_hz: sp.peak_hz,
        centroid_hz: sp.centroid,
        bandwidth_hz: sp.bandwidth,
        low_frac: sp.low_frac,
        high_frac: sp.high_frac,
        peak_frac: sp.peak_frac,
        burstiness: if wmean > 1e-12 { wstd / wmean } else { 0.0 },
        crest: hp.iter().fold(0.0f64, |m, v| m.max(v.abs())) / hp_rms.max(1e-12),
        env_long_un,
        env_trans_um,
        long_peak_hz: sp_long.peak_hz,
        long_peak_frac: sp_long.peak_frac,
        long_hp_rms_un: rms_of(&hp_long),
    };
    let (kind_id, confidence) = classify_rules(&f);
    Classification { kind_id, name: class_name(kind_id), confidence, features: f }
}

/// The decision rules on their own: (class id, rule score).
fn classify_rules(f: &ClassFeatures) -> (u8, f64) {
    if f.raw_rms_um < 0.02 {
        (0, 0.95) // nothing moves
    } else if f.crest > 9.0 && f.peak_frac < 0.35 {
        (5, 0.85) // rain: isolated spikes with no preferred frequency
    } else if f.peak_hz >= 80.0 && f.peak_frac > 0.4 {
        (2, (0.5 + 0.45 * f.peak_frac).min(0.95)) // buzz: a steady high tone
    } else if f.low_frac > 0.93 && f.peak_hz < 12.0 {
        (4, 0.85) // wind: smooth sway, nothing above ~10 Hz
    } else if f.peak_hz >= 20.0 && f.peak_frac > 0.6 {
        (1, (0.5 + 0.45 * f.peak_frac).min(0.95)) // prey: the struggle band
    } else if f.peak_hz < 25.0 && f.low_frac > 0.15 {
        (3, 0.75) // mate: slow repetition with a comb of overtones
    } else if f.peak_hz < 80.0 {
        (1, 0.40)
    } else {
        (5, 0.40)
    }
}
/// Number of classification variants; 0..3 set the thresholds, the rest
/// are held out.
pub const CLASS_VARIANTS: usize = 6;
pub const CLASS_TUNING_VARIANTS: usize = 3;

/// One classification experiment cell: a known source (kind_id as in the
/// UI), with variants differing in frequency, position and strength, run
/// for 0.75 s and classified from the leg signal alone.
pub fn classify_cell(base: &Params, kind_id: u8, variant: usize) -> Classification {
    let v = variant % CLASS_VARIANTS;
    let mut p = base.clone();
    p.signal_thread = false;
    let mut sim = Sim::new(p);
    sim.reseed(0x51AB_77C1 + (kind_id as u64) * 7919 + (v as u64) * 104729);
    let ang: f64 = [0.6, 2.4, 4.2, 1.1, 3.7, 5.9][v];
    let rf = [0.65, 0.65, 0.65, 0.45, 0.75, 0.88][v];
    let kind = match kind_id {
        1 => SourceKind::Prey,
        2 => SourceKind::Buzz,
        3 => SourceKind::Mate,
        4 => SourceKind::Wind,
        5 => SourceKind::Rain,
        _ => SourceKind::None,
    };
    let rf = if kind == SourceKind::Mate { 0.97 } else { rf };
    sim.set_source_settled(Source {
        kind,
        x: rf * base.radius * ang.cos(),
        y: rf * base.radius * ang.sin(),
        mass: 8.0e-5,
        freq: match kind {
            SourceKind::Buzz => [105.0, 150.0, 210.0, 95.0, 165.0, 245.0][v],
            SourceKind::Mate => [4.0, 6.0, 9.0, 3.5, 7.0, 10.0][v],
            _ => [24.0, 35.0, 48.0, 26.0, 38.0, 60.0][v],
        },
        force: match kind {
            SourceKind::Wind => [2.0e-4, 3.5e-4, 5.5e-4, 1.0e-4, 4.0e-4, 9.0e-4][v],
            _ => [3.5e-4, 3.5e-4, 3.5e-4, 1.5e-4, 6.0e-4, 3.5e-4][v],
        },
        impact_v: 0.0,
    });
    sim.advance_sampled(0.75);
    sim.classify()
}

// ----------------------------------------------------- glue attenuation

pub struct Transfer {
    pub force_un: f64,  // RMS force driving the source
    pub source_um: f64, // transverse RMS at the source
    pub legs_um: f64,   // transverse RMS over the legs
    pub legs_un: f64,   // delta-tension RMS over the legs
}

impl Transfer {
    /// Share of the source's motion that reaches the legs.
    pub fn ratio(&self) -> f64 {
        self.legs_um / self.source_um.max(1e-12)
    }
}

/// Steady transfer from a standard-mass buzz source at 0.75 R to the legs.
/// Leg motion alone says little about the web: the fly's own inertia makes
/// it move as 1/f^2 for a fixed force. Dividing by the motion at the source
/// leaves the propagation.
pub fn buzz_transfer(base: &Params, freq: f64, glue: bool) -> Transfer {
    let mut p = base.clone();
    p.glue = glue;
    p.signal_thread = false;
    let mut sim = Sim::new(p);
    sim.set_source_settled(Source {
        kind: SourceKind::Buzz,
        freq,
        ..standard_prey(0.75 * base.radius, PI / 6.0)
    });
    sim.advance_sampled(0.25); // start-up bounce of the attached mass decays
    // project onto the driving frequency under a Hann window, so what is
    // left of the slow bounce does not leak in
    let (t0, span) = (sim.time, 0.2);
    let w = 2.0 * PI * freq;
    let mut acc = [[0.0; 2]; 18]; // 8 transverse, 8 longitudinal, source, force
    let mut n = 0.0;
    while sim.time < t0 + span {
        sim.step_raw();
        let hann = 1.0 - (2.0 * PI * (sim.time - t0) / span).cos();
        let (sn, cs) = (w * sim.time).sin_cos();
        let z_src: f64 = sim.src_nodes.iter().map(|&(i, q)| q * sim.pos[i][2]).sum();
        let force = sim.source_force(sim.time)[2];
        for (k, a) in acc.iter_mut().enumerate() {
            let x = match k {
                0..=7 => sim.pos[sim.trans_node[k]][2] * 1e6,
                8..=15 => {
                    let s = &sim.springs[sim.leg_spring[k - 8]];
                    (s.tension - s.t0) * 1e6
                }
                16 => z_src * 1e6,
                _ => force * 1e6,
            };
            a[0] += x * sn * hann;
            a[1] += x * cs * hann;
        }
        n += 1.0;
    }
    let rms = |a: &[f64; 2]| a[0].hypot(a[1]) * 2.0 / n / 2f64.sqrt();
    let over = |r: std::ops::Range<usize>| {
        (acc[r].iter().map(|a| rms(a).powi(2)).sum::<f64>() / 8.0).sqrt()
    };
    Transfer {
        force_un: rms(&acc[17]),
        source_um: rms(&acc[16]),
        legs_um: over(0..8),
        legs_un: over(8..16),
    }
}

// ------------------------------------------------------------ validation

pub struct Anchor {
    pub name: &'static str,
    pub model: f64,
    pub expected: f64,
    pub unit: &'static str,
    pub tol_frac: f64,
    pub note: &'static str,
    /// true: pass when model <= expected; false: within tol of expected
    pub upper_bound: bool,
}

impl Anchor {
    pub fn pass(&self) -> bool {
        if self.upper_bound {
            self.model <= self.expected
        } else {
            (self.model - self.expected).abs() <= self.tol_frac * self.expected.abs()
        }
    }
}

/// One isolated radial on the network solver: no spiral, gravity, air or
/// material damping; the hub is held. Tests start from its equilibrium.
fn isolated_radial(p: &Params) -> Sim {
    let mut q = p.clone();
    q.gravity = false;
    q.air_drag = 0.0;
    q.glue = false;
    q.failure = false;
    q.zeta_radial = 0.0;
    q.signal_thread = false;
    let mut sim = Sim::new(q);
    sim.base_mass.fill(1e-9);
    for i in 0..sim.springs.len() {
        let s = &mut sim.springs[i];
        if s.kind == SpringKind::Spiral || s.radial_idx != 0 {
            s.alive = false;
        } else {
            let m = 0.5 * p.radial_mu() * s.built;
            for j in [s.a, s.b] {
                sim.base_mass[j] = if sim.base_mass[j] == 1e-9 { m } else { sim.base_mass[j] + m };
            }
        }
    }
    sim.fixed[0] = true;
    sim.mass = sim.base_mass.clone();
    sim.update_node_coeffs();
    sim.relax();
    sim.home = sim.pos.clone();
    sim
}

/// Tension of the isolated radial. It is ~15% below the prestress because
/// the thread straightens once the spiral stops bending it.
fn isolated_tension(sim: &Sim) -> f64 {
    sim.springs.iter()
        .find(|s| s.radial_idx == 0 && s.ring_idx == 3)
        .map_or(f64::NAN, |s| s.tension)
}

/// Fundamental frequency of the isolated radial after a sine-shaped
/// release, transverse (axis 2) or longitudinal (along the thread).
fn radial_fundamental(p: &Params, longitudinal: bool) -> f64 {
    let mut sim = isolated_radial(p);
    let len = p.radius * FRAME_RATIO;
    let amp = if longitudinal { 2.0e-6 } else { 2.0e-4 };
    let along = |sim: &Sim, nd: usize| {
        let (h, q) = (sim.home[nd], sim.pos[nd]);
        let r = h[0].hypot(h[1]);
        if longitudinal {
            ((q[0] - h[0]) * h[0] + (q[1] - h[1]) * h[1]) / r
        } else {
            q[2]
        }
    };
    let nodes: Vec<usize> = (0..p.rings - 1).map(|ring| sim.node_idx(ring, 0)).collect();
    for &nd in &nodes {
        let h = sim.home[nd];
        let r = h[0].hypot(h[1]);
        let u = amp * (PI * r / len).sin();
        if longitudinal {
            sim.pos[nd][0] += u * h[0] / r;
            sim.pos[nd][1] += u * h[1] / r;
        } else {
            sim.pos[nd][2] = u;
        }
    }
    // zero crossings of the modal amplitude
    let modal = |sim: &Sim| nodes.iter().map(|&nd| along(sim, nd)).sum::<f64>();
    let (mut prev, mut crossings) = (modal(&sim), Vec::new());
    while crossings.len() < 5 && sim.time < 0.05 {
        sim.step_raw();
        let u = modal(&sim);
        if prev > 0.0 && u <= 0.0 {
            crossings.push(sim.time - sim.dt * u / (u - prev));
        }
        prev = u;
    }
    if crossings.len() < 2 {
        return f64::NAN;
    }
    (crossings.len() - 1) as f64 / (crossings[crossings.len() - 1] - crossings[0])
}

/// Arrival times at the hub-side sensor node of a short tap applied far out
/// on the isolated radial: (longitudinal, transverse, path length). The tap
/// is centred on t = 0.
fn tap_arrivals(p: &Params) -> (f64, f64, f64) {
    let near = p.sensor_ring();
    let far = p.rings - 5;
    let path = p.ring_radius(far) - p.ring_radius(near);
    let run = |longitudinal: bool, width: f64, window: f64| {
        let mut sim = isolated_radial(p);
        let (src, nd) = (sim.node_idx(far, 0), sim.node_idx(near, 0));
        let h = sim.home[src];
        let r = h[0].hypot(h[1]);
        let dir = if longitudinal { [-h[0] / r, -h[1] / r, 0.0] } else { [0.0, 0.0, 1.0] };
        let (mut best, mut t_best) = (0.0, f64::NAN);
        while sim.time < window {
            let f = 1.0e-6 * half_sine(sim.time, width);
            for c in 0..3 {
                sim.vel[src][c] += f * dir[c] * sim.dt_over_m[src];
            }
            sim.step_raw();
            let v: f64 = (0..3).map(|c| sim.vel[nd][c] * dir[c]).sum();
            if v > best {
                best = v;
                t_best = sim.time;
            }
        }
        t_best - 0.5 * width
    };
    let t_l = path / p.c_longitudinal();
    let t_t = path / p.c_transverse();
    (run(true, 3.0e-5, 1.4 * t_l + 1.5e-5), run(false, 3.0e-4, 1.2 * t_t + 1.5e-4), path)
}

/// Static deflection of the isolated radial under a small transverse point
/// load, and the string-theory value F a b / (T L).
fn point_load(p: &Params) -> (f64, f64) {
    let mut sim = isolated_radial(p);
    let tension = isolated_tension(&sim);
    let ring = p.rings / 2;
    let nd = sim.node_idx(ring, 0);
    let f_ext = 2.0e-6;
    // overdamped relaxation: the slowest mode decays in a few ms
    for i in 0..sim.n {
        sim.decay[i] = (-2.0 * 2.0 * PI * 450.0 * sim.dt).exp();
    }
    while sim.time < 0.02 {
        sim.vel[nd][2] += f_ext * sim.dt_over_m[nd];
        sim.step_raw();
    }
    let len = p.radius * FRAME_RATIO;
    let a = p.ring_radius(ring);
    (sim.pos[nd][2], f_ext * a * (len - a) / (tension * len))
}

/// Relative energy change of the plucked, fully undamped web over 10 ms.
fn energy_drift(p: &Params) -> f64 {
    let mut q = p.clone();
    q.air_drag = 0.0;
    q.glue = false;
    q.failure = false;
    q.zeta_radial = 0.0;
    q.zeta_spiral = 0.0;
    q.hub_damp = 0.0;
    let mut sim = Sim::new(q);
    let e0 = sim.energy();
    for (i, w) in sim.attach_nodes(0.6 * p.radius, 0.0) {
        sim.vel[i][2] = 2.0 * w;
    }
    let e1 = sim.energy();
    // average over an oscillation: a symplectic step conserves energy only
    // up to a bounded ripple
    let mut mean = 0.0;
    for _ in 0..100 {
        sim.advance(1.0e-4);
        mean += sim.energy() / 100.0;
    }
    (mean - e1).abs() / (e1 - e0)
}

pub fn validate(p: &Params) -> Vec<Anchor> { validate_inner(p, true) }

/// Run the anchors; `full = false` skips the slow localisation set.
pub fn validate_inner(p: &Params, full: bool) -> Vec<Anchor> {
    let within = |name, model, expected, unit, tol_frac, note| Anchor {
        name, model, expected, unit, tol_frac, note, upper_bound: false,
    };
    let at_most = |name, model, expected, unit, note| Anchor {
        name, model, expected, unit, tol_frac: 0.0, note, upper_bound: true,
    };
    let c_l = p.c_longitudinal();
    let c_t = (isolated_tension(&isolated_radial(p)) / p.radial_mu()).sqrt();
    let len = p.radius * FRAME_RATIO;

    type Job<'a> = Box<dyn Fn() -> Vec<Anchor> + Sync + 'a>;
    let mut jobs: Vec<Job> = vec![
        Box::new(|| vec![within("isolated radial, transverse f1 = c_t / 2L",
            radial_fundamental(p, false), c_t / (2.0 * len), "Hz", 0.02,
            "sine release on the network solver")]),
        Box::new(|| vec![within("isolated radial, longitudinal f1 = c_l / 2L",
            radial_fundamental(p, true), c_l / (2.0 * len), "Hz", 0.02,
            "same, displaced along the thread")]),
        Box::new(|| {
            let (tl, tt, path) = tap_arrivals(p);
            vec![
                within("transverse tap travels at sqrt(T/mu)", path / tt, c_t, "m/s", 0.08,
                    "peak arrival between two rings; the discrete chain lags slightly"),
                within("longitudinal tap travels at sqrt(E/rho)", path / tl, c_l, "m/s", 0.10,
                    "arrives first: the forerunner"),
            ]
        }),
        Box::new(|| {
            let (d, want) = point_load(p);
            vec![within("static point load F a b / (T L)", d, want, "m", 0.04,
                "small transverse load, isolated radial")]
        }),
        Box::new(|| vec![at_most("energy drift of the undamped web", energy_drift(p), 0.02, "",
            "fraction of pluck energy over 10 ms")]),
        Box::new(|| {
            let mut sim = Sim::new(p.clone());
            sim.advance_sampled(0.1);
            let e = sim.env_long.iter().fold(0.0f64, |m, v| m.max(v.sqrt()));
            vec![at_most("leg signal in silence", e * 1e6, 0.001, "uN",
                "the resting web is a true equilibrium")]
        }),
        Box::new(|| {
            let t = buzz_transfer(p, 180.0, true);
            let w = 2.0 * PI * 180.0;
            let want = t.force_un / (8.0e-5 * w * w);
            vec![within("180 Hz buzz moves the fly by F / (m w^2)", t.source_um, want, "um", 0.10,
                "above the bounce resonance a fly is limited by its own mass")]
        }),
    ];
    if full {
        jobs.push(Box::new(|| {
            let lib = [Library::default()];
            let grid: Vec<(f64, f64)> = [0.45, 0.65, 0.85].iter()
                .flat_map(|&rf| (0..8).map(move |k| (rf, k as f64 * PI / 4.0 + 0.31)))
                .collect();
            let res = par_map(&grid, |&(rf, a)| localize_test(p, &lib, rf * p.radius, a)[0]);
            let dir: Vec<f64> = res.iter().map(|l| l.dir_err_deg).collect();
            let dst: Vec<f64> = res.iter().map(|l| l.dist_err_m).collect();
            vec![
                at_most("prey direction error, median of 24", median(&dir), 6.0, "deg",
                    "fused estimator, default web, off the library grid"),
                at_most("prey distance error, median of 24", median(&dst), 0.025, "m",
                    "always guessing 0.6 R would score 24 mm on this grid"),
            ]
        }));
    }
    let mut out = vec![within("longitudinal / transverse speed ratio", c_l / p.c_transverse(), 11.0, "x", 0.45,
        "parameters: about an order of magnitude (Mortimer et al.)")];
    out.extend(par_map(&jobs, |j| j()).into_iter().flatten());
    let wet = Params { humidity: 1.0, ..p.clone() };
    out.push(within("supercontraction slows longitudinal waves",
        wet.c_longitudinal() / c_l, 0.35, "x", 0.5,
        "parameters: wet dragline loses stiffness"));
    out
}
