# Spider-web vibration lab

**Live demo:** https://BoykoNeov.github.io/spider-web-vibration-lab/ (single-file WASM build, runs entirely in your browser)

MIT licensed.

An orb web as a sensor network: prey localisation from thread tension.
Interactive simulator with one zero-crate Rust core for desktop (Windows)
and browser (WASM).

## Run it

- **Windows**: double-click `spiderweb-gui.exe` — it serves the lab on
  127.0.0.1 and opens your browser. Fully offline, nothing to install.
  Close the console window to stop.
- **Browser**: open `web/index.html` (single file, WASM embedded).
- **CLI**: `spiderweb validate [--quick] | calibrate | localize | localize-template | hunt | geometry | classify [--verbose] | glue | escape [mN] | bench | scenario | legs <deg> <r_frac>`

Click the web to drop prey there. Try the **guided tour**, then: wing
buzz vs wind (spectrum + classifier readout), **Start hunt** (the spider
acts on its estimate only — then try it in signal-thread mode),
humidity 100% (supercontraction), cutting the radial to the prey, the
Zygiella free sector, *Calibrate estimator*, *Localisation accuracy
map*, *Web geometry optimisation* and the *classification confusion
matrix*. **Copy share link** encodes the whole scenario in the URL;
scenarios also save/load as versioned JSON. Hold the pointer over any
control for a short explanation.

## Build from source

Needs Rust (https://rustup.rs). No crates are downloaded.

```
cargo build --release          # CLI + GUI (GUI embeds web/index.html)
./build-wasm.sh                # rebuild WASM + single-file web app
build-windows.bat              # on Windows: rebuild the .exe files
cargo test --release           # physics tests
```

## Layout

- `src/lib.rs` — the physics core (network, sources, sensors, estimator,
  calibration, validation anchors)
- `src/wasm.rs` — hand-written WASM exports (zero imports)
- `src/ui.html` — the lab interface (WASM embedded at build time)
- `src/main.rs` — CLI; `src/bin/spiderweb-gui.rs` — desktop GUI server
- `docs/PHYSICS.md` — model, anchors, limitations
- `docs/DECISIONS.md` — why it is built this way
