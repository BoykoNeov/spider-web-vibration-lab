# Decision log

Entries are kept as written. D21–D27 (v0.4.0) replace parts of D2, D4–D11,
D16–D18 and D20, whose measured numbers came from a web that had not settled.

- **D1 — One Rust core, three surfaces.** Zero external crates; the same
  `src/lib.rs` compiles to the CLI, the Windows GUI executable (which
  serves the single-file WASM lab on 127.0.0.1) and the browser space.
  No JavaScript physics port.
- **D2 — Explicit mass–spring network, not modal/FE.** The challenge named
  for this project was a fast string-network solver. Semi-implicit Euler
  with dt from the stiffest segment (dt ≈ 2.8 µs default) resolves
  longitudinal waves directly; ~0.1× real time on a throttled VM, slow
  motion in the UI is therefore honest physics, not an animation trick.
- **D3 — Prestress via rest length.** Springs are built shorter than the
  web geometry (rest = L/(1+T₀/EA)), so geometric (tension) stiffness and
  transverse wave speed emerge from the network instead of being imposed.
- **D4 — Dashpot sized by the light end.** Sizing segment damping by mean
  node mass made the hub segment (spider mass vs light ring node)
  explicit-unstable. Damping uses min(m_a, m_b).
- **D5 — Legs read beyond the grip point.** Sensors read the radial
  segment at ring 2, not the hub segment: hub motion toward the prey
  stretches far-side hub segments and flips the longitudinal dipole.
- **D6 — Stiff hub by default.** Spider mass 0.8 g with strong hub
  damping (leg grip). Mortimer et al. found a stiff hub aids information
  transfer; in this model a loose hub destroys the direction cue.
- **D7 — Gravity on by default.** In-plane gravity sag couples transverse
  motion into Δtension. Without it the longitudinal cue is second-order
  and localisation collapses — kept as a toggle so users can see it.
- **D8 — Estimator fuses both dipoles.** Mortimer et al. (2019):
  longitudinal amplitude comparison → direction, transverse → distance.
  Here the transverse pattern proved the more robust direction cue, so
  direction fuses both dipoles by confidence and distance uses the
  transverse/longitudinal ratio. Both cues are displayed separately.
- **D9 — Per-sector distance calibration.** Gravity makes the ratio curve
  direction-dependent; calibration is measured in four sectors with a
  standard prey and inverted by nearest sector. Recalibration is explicit
  (button / CLI), never silently refit.
- **D10 — Window-integrated estimates.** Single-instant estimates jump
  with prey burst gating; tests and calibration average over ~0.15 s,
  matching the UI smoothing and, presumably, the spider.
- **D11 — Template-matching estimator alongside the dipole.** A library of
  8-leg log-amplitude patterns (12 directions × 4 distances, standard prey)
  is matched with mean-centred pattern distance + ratio term and softmax
  weighting. It captures anisotropy and dipole flips the two-parameter fit
  cannot, at the cost of a measured library per web. Default mode fuses
  dipole and template by confidence; either can be selected alone, and the
  accuracy map is the arbiter. A measured default library ships in
  `src/templates_default.rs`.
- **D12 — Signal-thread mode is physical, not a UI trick.** The spider mass
  moves to a retreat node off the web, connected by a real thread chain
  through the free sector; all leg sensors read that one thread, so the
  amplitude pattern is flat and direction confidence collapses on its own
  (Mortimer et al. 2019: locational information unavailable from a single
  thread when input angle is unknown). Amplitude/frequency still arrive.
- **D13 — Silk nonlinearity + failure + escape.** Dragline stiffens at high
  strain (tension ∝ e + 25e³), flagelliform much less; threads break at
  breaking strain (radial 30%, spiral 120%) and accumulate fatigue damage
  above 40% of breaking strain, so a strong prey saws through the capture
  spiral. Escape progress grows with struggle strength and broken spiral
  fraction near the prey; at 1 the prey tears free. Toggleable.
- **D14 — Sonification maps the leg signal, not the source.** Tone pitch
  follows the leg-tension spectrum peak (×4 into audibility), loudness the
  leg envelope, stereo pan the estimated direction; thread breaks snap.
  What you hear is what the spider knows, including its mistakes.
- **D15 — Hunt game is a behavioural layer over the estimator, never over
  ground truth.** State machine listen (0.18 s integrating estimate()) →
  turn (6 rad/s) → run (0.35 m/s) to the estimated point. The true prey
  position is read only to score grab (within 30 mm) vs miss; the prey
  escape progress is the timer. The spider's visual position moves, but
  web physics / leg sensors stay at the hub (or retreat) — a documented
  simplification: a real spider's legs leave the hub, changing the sensor
  geometry mid-run. In signal-thread mode the same machine runs from the
  retreat on a direction estimate that carries no information, which is
  the point of the comparison.
- **D16 — Geometry optimisation scores dipole error vs total silk
  length, templates excluded.** The shipped template library was measured
  on the default web; using it to score other geometries would rig the
  sweep. Every geometry (including the default) is scored with the
  dipole estimator on the same coarse 8-position grid, cost is total
  built thread length with the radial/spiral split reported, and the
  reading is the Pareto front, not a single "optimal" web.
- **D17 — Classification is interpretable rules, no ML.** Features are
  named physical quantities of the leg-tension history (spectrum peak /
  centroid / bandwidth, low/high band fractions, burstiness, crest,
  dipole confidence); thresholds are set from the measured feature table
  (`spiderweb classify --verbose`) and every wrong answer can be traced
  to the feature that misled it. Confidence is a rule score, not a
  calibrated probability.
- **D18 — Scenario state is one validated object for hash, JSON and UI.**
  Share links encode it in the URL hash, save/load uses versioned JSON
  (`spiderweb-scenario` v1); both paths validate every field and range
  before touching any control, so a bad link/file leaves the running
  state unchanged.
- **D19 — Guided tour outlines real sections, text names real
  features.** Seven steps (scenarios, web, estimate, sensors/spectrum,
  hunt, web & silk, experiments), Back/Next/Close with counter and
  keyboard support; no separate tour-only state.
- **D20 — Glue microstructure is a standard linear solid in the capture
  spiral, default on.** Equilibrium flagelliform spring in parallel with
  a Maxwell arm (k_g = 15× spiral stiffness, relaxation τ = 0.6 ms,
  exact exponential integration — explicit Euler on the arm is unstable
  coupled to the light inner-ring nodes). Static equilibrium is
  unchanged (the arm relaxes to zero), dynamic stiffness/loss are
  frequency-dependent. Parameters are order-of-magnitude
  phenomenological values, not measured constants: aggregate-glue
  rheology at these scales is not pinned down in the literature we used.
  Default on because it is the more physical spiral and the estimator
  shift at the standard prey is small (see PHYSICS.md); the shipped
  calibration/templates were regenerated with it on, and the toggle
  recovers the v0.2 spiral exactly.
- **D21 — The rest state is solved, not waited for (replaces the 7 ms
  settle).** The web needs about a second to sag under the spider, so every
  earlier calibration, template, threshold and sweep measured that drift:
  legs read up to 24 µN in silence. Dynamic relaxation now finds equilibrium
  in about 60 ms, and experiments also settle the prey first.
- **D22 — Threads cannot push, and the spider weighs 0.3 g (replaces D6).**
  At 0.8 g the weight nearly equalled the total prestress. Thirty-five radial
  segments were in compression, which silk cannot carry. At 0.3 g none go
  slack; the slider still allows a heavy spider.
- **D23 — Contrast instead of the transverse/longitudinal ratio, and a denser
  library instead of calibration (replaces D8, D9 and part of D11).** The
  ratio is not monotone with distance. The library has 24 × 4 patterns.
  Localisation is tested only at positions off that grid.
- **D24 — Aerodynamic drag per thread.** One damping rate for every node was
  about 100 times too weak for silk and too strong for bodies.
- **D25 — FFT instead of 48 log-spaced probes (updates D17).** Tones between
  probes were missed: a 150 Hz buzz showed as 71 Hz. Half of the recognition
  grid is now held out from threshold setting.
- **D26 — Glue does not filter high frequencies (corrects D20).** The fall
  with frequency reported there was the fly's own inertia. Divided by the
  motion at the source, transfer is flat and the same with glue off.
- **D27 — Browser experiments run in workers.** Cells are independent, so a
  pool of workers, each with its own WASM instance, runs them while the web
  keeps moving. The page falls back to the main thread where workers are
  blocked. Scenario format v2 adds spider mass, spiral turns, landing speed
  and colour mode; v1 links and files still open.
