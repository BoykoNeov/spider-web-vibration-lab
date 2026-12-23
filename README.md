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
- **CLI**: `spiderweb <command>`

| command | what it does |
|---|---|
| `validate [--quick]` | check the solver against theory; exit code 1 on failure |
| `localize [--build]` | localisation error of each estimator (`--build` measures a library first) |
| `library` | swing contrast against distance in the shipped library |
| `hunt`, `geometry`, `classify [--verbose]`, `glue` | the experiments in docs/PHYSICS.md |
| `escape [mN]`, `legs <deg> <r/R> [key=value …]`, `scenario` | single runs |
| `templates` | regenerate `src/templates_default.rs` |
| `bench` | solver speed |

Click the web to drop prey there. The filled dot is the true position, the
ring is the spider's estimate. Try the guided tour, then **Start hunt**, the
signal thread, 100% humidity, or cutting the radial that leads to the prey.
**Copy link** puts the whole scenario in the URL.

## Build from source

Needs Rust (https://rustup.rs). No crates are downloaded.

```
cargo build --release          # CLI + GUI (GUI embeds web/index.html)
./build-wasm.sh                # rebuild WASM, web/index.html and the Pages copy index.html
build-windows.bat              # on Windows: rebuild the .exe files
cargo test --release           # physics tests
```

After a change to the physics or the default web, regenerate the shipped
library (a test fails if it is stale):

```
spiderweb templates > /tmp/t.rs && mv /tmp/t.rs src/templates_default.rs
```

## Layout

- `src/lib.rs` — the physics core (network, sources, sensors, estimators,
  experiments, validation checks)
- `src/templates_default.rs` — generated pattern library
- `src/wasm.rs` — hand-written WASM exports (zero imports)
- `src/ui.html` — the lab interface (WASM embedded at build time)
- `src/main.rs` — CLI; `src/bin/spiderweb-gui.rs` — desktop GUI server
- `docs/PHYSICS.md` — model, anchors, limitations
- `docs/DECISIONS.md` — why it is built this way
