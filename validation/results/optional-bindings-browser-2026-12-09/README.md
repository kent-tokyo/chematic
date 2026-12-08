# Optional WASM bindings: local browser verification

This is a local integration check of **unmerged** sources, not verification of
an npm release or deployed site. The binding feature-policy tree was commit
`6441262845c25798197f5d597dc58a3dc5807e39` (#1820), whose base is a temporary
combined snapshot; the Playground files came from commit
`841055dda4973c39860c3283afd721f736f65b34` (#1780). The snapshot must not be
merged to main as a substitute for reviewing its component PRs.

The two WASM packages were generated from the first tree on macOS arm64,
using Rust 1.100.0, `wasm-pack 0.15.0`, `wasm-bindgen 0.2.130`, release mode,
`--target web`, and `--no-opt`. One build enabled `surface,trajectory`; the
other used neither feature. `--no-opt` omits wasm-opt and these builds are not
the published npm artifact. The app and generated JS/WASM hashes are recorded
in `result.json`, `firefox.json` and `webkit.json`.

Headless Chrome 158.0.8127.108, Firefox 146.0.1 and Playwright WebKit 26.0
loaded the full Playground. Both packages validated `CCO`, parsed an eight-value Cube grid and parsed one LAMMPS dump
frame. In the full package, the surface and trajectory exports were functions;
a two-frame, one-atom RMSF calculation returned 1 Å. In the minimal package,
the two optional exports and `TrajectoryRmsf` were absent. The full Playground
rendered a signed 20-triangle mesh and an X slice with min −4/max −1; the OBJ
download contained 22 vertices and 20 faces. No JavaScript page error was
observed. At a 390×844 emulated viewport there was no document-level horizontal
overflow. Rendered screenshots for all three engines were inspected locally;
an emulated viewport is not a physical device. Identical inputs reproduced each
browser's result JSON byte-for-byte in a second run.

To reproduce, build full and minimal packages in an isolated checkout of the
binding tree, and export the `demo/` directory from the Playground commit:

```sh
wasm-pack build crates/chematic-wasm --target web --release --no-opt --mode no-install \
  --out-dir /tmp/chematic-full -- --features surface,trajectory --locked --offline
wasm-pack build crates/chematic-wasm --target web --release --no-opt --mode no-install \
  --out-dir /tmp/chematic-min -- --locked --offline
python3 scripts/diagnostics/optional_bindings_browser.py \
  --demo /path/to/playground/demo --full /tmp/chematic-full --minimal /tmp/chematic-min \
  --engine chromium --chrome /path/to/Chrome --output /tmp/optional-browser.json
# For Playwright-managed Firefox or WebKit, omit --chrome and set --engine.
```

These are macOS headless-engine observations, including Playwright WebKit rather
than a Safari application or iOS device. They do not cover the published
distribution, all feature combinations at runtime or physical mobile hardware.
The dependency matrix and Python-wheel checks are documented in the PR
separately.
