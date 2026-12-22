# Spider-web vibration lab — model, anchors, limitations

## What is modelled

An orb web as a prestressed mass–spring network, integrated explicitly
(semi-implicit Euler, dt ≈ 2.8 µs on the default web — set by the stiffest
segment's longitudinal mode). One zero-crate Rust core powers the CLI, the
Windows GUI executable and the browser build (WASM); there is no second
implementation to drift.

- **Radial threads** (major ampullate / dragline silk): stiff
  (E = 6 GPa default), diameter 3.2 µm, prestress tension 300 µN.
  Transverse wave speed c_t = √(T/μ) ≈ 170 m/s; longitudinal
  c_l = √(E/ρ) ≈ 2.15 km/s — an order of magnitude apart, as measured
  (Mortimer et al. 2014/2016/2019).
- **Capture spiral** (flagelliform + aggregate glue): compliant
  (E = 20 MPa), low tension (20 µN), mass raised by glue droplets,
  viscoelastic damping ratio ζ = 0.3 vs 0.015 for radials. It couples
  radials and absorbs energy; it is a poor signal line, as in life.
- **Geometry**: 28 radials × 17 rings (hub → capture edge → fixed frame
  ring), capture radius 16 cm, slight angular drift per ring mimicking the
  continuous spiral. Optional Zygiella-style free sector (missing capture
  spiral in a wedge).
- **Spider**: hub node with body mass (0.8 g, large female *Araneus*) and
  strong hub damping representing stiff leg grip. Eight legs read the
  radial segment just beyond their grip point (ring 2): longitudinal
  signal = Δtension, transverse = out-of-plane displacement. Signals are
  high-passed (static sag removed) and RMS-enveloped (τ = 35 ms).
- **Gravity** acts in the web plane (vertical web) on spider and prey.
  This is not cosmetic: the sag couples transverse motion into tension
  fluctuations. With gravity off, Δtension becomes second-order in the
  transverse displacement and the longitudinal cue nearly vanishes —
  verified in the model, and a plausible reason vertical orb webs work
  as well as they do.
- **Sources**: struggling prey (burst-gated broadband force, attached
  mass, impact velocity), wing buzz (continuous, higher frequency),
  mate courtship plucks at the edge, distributed wind, rain impulses,
  single pluck. Prey mass is distributed over the four nearest nodes.

## Localisation estimator

Following Mortimer, Soler, Wilkins & Vollrath (2019), who showed with FE
model webs that comparing longitudinal amplitude between eight hub sensors
encodes source **direction** and transverse amplitude encodes **distance**:

- Direction: dipole fit a_i ≈ A₀ + A_c·cosθ_i + A_s·sinθ_i of the 8-leg
  amplitude pattern, computed for both longitudinal and transverse
  amplitudes and fused weighted by dipole confidence (dipole/mean).
  In this network the transverse pattern is the more robust direction cue
  (the longitudinal dipole can flip when hub motion stretches far-side
  radials); the UI shows both cues separately so the disagreement is
  visible rather than hidden.
- Distance: transverse/longitudinal RMS ratio, inverted against a
  calibration table (standard prey at five distances in four sectors —
  gravity makes the web anisotropic, so one curve is not enough).
  Calibration is a button in the UI and `spiderweb calibrate` on the CLI;
  a measured default table ships for the default web.

## Validation anchors (`spiderweb validate`)

Analytic string results run through the same network solver, plus
localisation performance on a grid. See the command output for current
numbers; the anchor set is:

1. Longitudinal/transverse speed ratio ~ an order of magnitude.
2. Single-radial fundamental f₁ = c_t/2L (spiral removed, pluck test).
3. Hub tension response precedes transverse-wave arrival
   (longitudinal forerunner).
4. Static point-load deflection δ = FL/4T.
5. Median prey direction / distance error over test positions.
6. Supercontraction (humidity → E and tension drop) slows both wave types.

## Known limitations (honest list)

- **Distance cue saturates** beyond ~0.6 R: the ratio curve flattens, so
  far-prey distance errors of several cm are normal. Direction stays good
  much farther out. This mirrors the biology — spiders often turn toward
  the prey first and refine on the way.
- **Prey directly above the hub** is the hardest direction (rear legs,
  near-symmetric pattern); errors there are larger.
- Silk is nonlinear with failure/fatigue (v0.2, D13) and the spiral has
  a viscoelastic glue arm (v0.3, D20), but there is still no hysteresis
  loop or strain-rate constitutive law measured from real silk; glue
  parameters are phenomenological.
- The spider is a point mass with grip damping, not an articulated body;
  leg mechanics and slit-sensilla transduction are not modelled.
- Air loading is a per-node viscous rate, not aerodynamics.
- Calibration assumes a standard prey; a much heavier or higher-frequency
  source biases the distance estimate (the ratio is frequency-dependent).

## Parameters and provenance

Silk density 1300 kg/m³; dragline modulus 5–10 GPa and diameter a few µm
for *Araneus*; flagelliform modulus orders of magnitude lower; radial
tensions of order 10² µN; longitudinal attenuation in the literature
0.2–0.3 dB/cm. Defaults sit mid-range; every one is a UI slider so the
sensitivity of localisation to each can be explored directly — that
exploration is the point of the lab.

## Expansions (v0.2)

- **Template matching**: pattern library over direction × distance;
  see D11. Compare estimator modes with `spiderweb localize-template`.
- **Signal thread**: Zygiella-style retreat monitoring; see D12. The
  accuracy map in this mode is expected to fail on direction — that is
  the published result, reproduced by the network rather than asserted.
- **Failure/escape**: nonlinear silk, breaking strain, fatigue, prey
  escape; see D13 and `spiderweb escape [force_mN]`.
- **Sonification**: leg-signal audio; see D14.

Measured estimator comparison (24-position grid, shipped defaults,
`spiderweb localize-template`, 2026-12-15): dipole median direction
error 15.7 deg / distance 27 mm; template 6.3 deg / 25 mm; fused
8.2 deg / 18 mm (p90 direction 25 deg, distance 44 mm).

## Expansions (v0.3)

- **Hunt game** (D15, `spiderweb hunt`): listen 0.18 s integrating
  estimate(), turn at 6 rad/s, run at 0.35 m/s to the estimated point;
  grab if the path comes within 30 mm of the true prey (ground truth
  used for scoring only), prey escape progress is the timer. Measured
  2026-12-21 over 8 positions (0.55R/0.80R × 25°/115°/205°/295°):
  on-hub fused **5/8 grabbed** (chance ≈4% for a random point at 30 mm
  grab radius; misses are the far positions, position error 33–57 mm),
  signal-thread **2/8** with estimator confidence 0.00 and median
  direction error over 90° — both signal-thread grabs are the same
  sector (295°), where the flat-pattern estimate's systematic bias
  happens to point near the prey. Escape progress only reached
  0.02–0.04 for a standard prey, so the timer binds only for strong
  prey. Caveat: the spider's visual position moves but leg sensors stay
  at the hub/retreat; a real spider re-samples as it runs.
- **Geometry optimisation** (D16, `spiderweb geometry`): 24 geometries
  (16/22/28/36 radials × 12/17/22 rings × free sector on/off), dipole
  median direction error over 8 positions vs total silk length.
  Measured 2026-12-21: best accuracy 36×22 free-sector, median error
  0.8° at 16.43 m silk; cheapest within 5° of best is 28×12
  free-sector, 3.1° at 10.32 m; the default 28×17 full web sits at
  6.6° / 13.76 m, and the cheapest web (16×12 free-sector, 8.14 m)
  still manages 19.1°. More radials help direction monotonically at
  fixed rings in most rows; the free sector usually helps accuracy per
  silk (it removes spiral that mostly absorbs signal). Caveat: a few
  geometries fail catastrophically under the dipole estimator
  (36×12: ~95–98° median, 28×12 full: 80.7°) — dipole flips at
  particular ring spacings, which template matching would likely mask;
  the sweep is deliberately dipole-only (D16), coarse (8 positions),
  and direction-only, so treat exact rankings as indicative.
- **Classification** (D17, `spiderweb classify --verbose`): rule-based
  on the strongest leg's Δtension history (recent 512 ms, detrended):
  spectrum peak/centroid/bandwidth, band fractions, burstiness, crest.
  Measured 2026-12-21: **18/18** on the 6-class × 3-variant grid
  (frequency/position/strength varied). Honest caveat: thresholds were
  tuned on this same grid, so 100% is a tuning-set score, not held-out
  accuracy; the confusions on the way there were buzz↔wind and
  rain↔buzz, separated by the mean transverse envelope (distributed
  sources raise all legs) and the tension channel's peak. Two model
  findings fell out: Δtension history is dominated by quasi-static sag
  drift (the estimator's pattern is largely quasi-static), so the
  classifier reads transverse displacement, high-passed at ~25 Hz to
  remove drum motion; and mate plucks produce transverse displacements
  two orders of magnitude above struggle in this model.
- **Scenario save/load + share link** (D18) and **guided tour** (D19):
  UI only; one validated state object, versioned JSON, hash-encoded
  links, invalid input rejected without touching state.
- **Glue microstructure** (D20, `spiderweb glue`): capture spiral as a
  standard linear solid (Maxwell arm k_g = 15× spiral stiffness,
  τ = 0.6 ms, exact exponential integration), default on. Static
  equilibrium unchanged; estimator at the standard prey shifts from
  36.8° to 38.7° estimated direction (true 30°) and ratio 0.25 → 0.23,
  so shipped calibration/templates were regenerated with glue on.
  Transverse leg transfer (80 mg buzz at 0.75R, RMS over legs) falls
  with frequency: 5.06 µm at 30 Hz → 2.36 µm at 180 Hz with glue on
  (ratio 0.47, −6.6 dB; anchor requires ≤0.60). The glue arm itself
  attenuates low-frequency transfer (−7% at 30 Hz vs glue off) and
  slightly stiffens high-frequency coupling (+2% at 180 Hz) — a
  frequency-dependent crossover, not uniform extra damping. Parameters
  are phenomenological order-of-magnitude values; aggregate-glue
  rheology is not pinned down by the sources used here, and the toggle
  recovers the v0.2 spiral exactly.
