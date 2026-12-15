# Decision log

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
