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
- Threads are linear-elastic with a Kelvin–Voigt-style dashpot; real silk
  is nonlinear, hysteretic and strain-rate dependent, and spiral glue
  droplets add their own dynamics. No thread failure except manual cuts.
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
