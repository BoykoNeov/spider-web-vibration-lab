# Spider-web vibration lab: model, checks, limits

Numbers below were measured with v0.4.0. Each comes from the command named
next to it.

## The model

An orb web as a prestressed mass–spring network, integrated explicitly
(semi-implicit Euler, 3.85 µs steps on the default web). The time step comes
from a bound on the stiffest node, counting springs, glue and dashpots. One
Rust core runs the CLI, the desktop app and the browser build.

- **Radial threads** (dragline silk): E = 6 GPa, 3.2 µm thick, prestress
  300 µN. Swings travel at √(T/μ) ≈ 170 m/s, tension pulses at
  √(E/ρ) ≈ 2.15 km/s.
- **Capture spiral**: E = 20 MPa, 20 µN, mass raised by glue droplets,
  damping ratio 0.3 (radials 0.015). A Maxwell arm models the glue.
- **Threads only pull.** A slack thread carries nothing.
- **Geometry**: 28 radials × 17 spiral turns, radius 160 mm, optional free
  sector. The legs hold the radials at the ring nearest 30 mm from the hub,
  whatever the number of turns.
- **Rest state**: solved by dynamic relaxation until residual forces are
  below 1e-11 N. Sag from the spider and prey is part of the rest shape, so
  silence reads as zero.
- **Spider**: 0.3 g at the hub with a damped grip. Eight legs read tension
  change and out-of-plane displacement, high-passed, then averaged.
- **Gravity** acts in the web plane. The sag couples swings into tension;
  without it tension changes are second-order in the swing.
- **Air**: slender-cylinder (Oseen) drag per length of thread. Wind acts
  through the same drag, so its strength is a gust speed. How much air drag
  matters in real webs is
  [debated](https://pmc.ncbi.nlm.nih.gov/articles/PMC3385755/).
- **Sources**: struggling prey (bursts), wing buzz, a courting male (one tug
  per period), wind, rain drops, and a 0.5 ms pluck. The force is shared by
  the nodes around the exact position.

## Localisation

[Mortimer et al. (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6544882/)
compared amplitudes between eight legs in model webs. This lab uses two
estimators:

- **Dipole**: a cosine fit of amplitude around the legs gives direction.
  Distance comes from the *contrast* of the swing pattern (largest leg over
  the geometric mean), which does not depend on source strength.
- **Library**: match the 16-value leg pattern against 96 measured ones
  (24 directions × 4 distances) by soft nearest neighbour.

The default blends both by confidence. A library belongs to one web, and the
page warns when the web has changed since it was measured.

Median (90th percentile) errors, 36 positions off the library grid,
`spiderweb localize`:

| source | direction | distance |
|---|---|---|
| standard prey, 35 Hz, 0.35 mN, 80 mg | 3.6° (7.5°) | 19 mm (47 mm) |
| 50 Hz, 0.2 mN | 3.1° | 17 mm |
| 28 Hz, 40 mg | 4.4° | 24 mm |

**Distance is barely encoded.** Always guessing 0.6 of the radius scores
21–24 mm. In this model the legs tell the spider where to turn, not how far
to run.

The tension cue alone is unreliable: its median error is 6–8°, but the 90th
percentile is near 140°, because hub motion also stretches far-side radials.
The page shows both cues separately.

## Checks

`spiderweb validate` runs 12 checks, 10 of them also in `cargo test`:
longitudinal and transverse fundamentals of an isolated radial, travel speed
of both wave types, static point-load deflection, energy conservation without
damping, silence, the inertia of a buzzing fly (simulated motion within 0.1%
of F/mω²), supercontraction, and localisation error.

## Results

- **Hunt** (`hunt`): from the hub 22 of 24 prey caught; from a retreat on one
  signal thread 4 of 24, with confidence 0. The signal thread carries no
  direction, so the spider always runs the same way.
- **Geometry** (`geometry`): 24 webs, dipole only, 8 positions. All score
  1.0–12.8° median.

  | web | direction error | silk |
  |---|---|---|
  | 36 × 22, free sector | 1.0° | 16.4 m |
  | 28 × 17, full (default) | 2.0° | 13.8 m |
  | 28 × 12, free sector | 3.3° | 10.3 m |
  | 16 × 12, free sector | 7.2° | 8.1 m |

- **Recognition** (`classify --verbose`): 18 of 18 on the sources used to set
  the thresholds, 17 of 18 on new ones (one male heard as prey).
- **Glue** (`glue`): the share of a buzzing fly's motion that reaches the
  legs is 0.040–0.043 from 30 to 240 Hz, with or without glue. The glue roughly
  doubles the very small tension signal.
- **Escape** (`escape 1.2`): a strong 300 mg prey breaks 4 threads and tears
  free after 1.7 s. A standard prey does not escape during a hunt.

## Limits

- The spider is a point mass. Leg mechanics and slit sensilla are not
  modelled, and the legs stay on the hub while the spider runs.
- Silk stiffens, fatigues and breaks, but has no measured hysteresis loop.
  Glue parameters are order-of-magnitude values.
- A fast landing leaves a slow bounce that can last seconds and make prey
  sound like a courting male. The classifier has no rule for it. Males
  tugging near 9–10 Hz can also be heard as prey.
- Accuracy is measured without sensor noise. Real errors would be larger.
- Below about 0.5 GPa with high tension, prestrain reaches the breaking
  strain and the web tears at rest.
