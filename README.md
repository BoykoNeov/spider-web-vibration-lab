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
- **CLI**: `spiderweb validate | calibrate | localize | bench | scenario | legs <deg> <r_frac>`

Click the web to drop prey there. Try: wing buzz vs wind (spectrum),
humidity 100% (supercontraction), cutting the radial to the prey, the
Zygiella free sector, then *Calibrate estimator* and *Localisation
accuracy map*.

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
