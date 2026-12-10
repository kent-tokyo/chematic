# Published WASM package in the Safari application (2026-12-10)

The published npm package `@kent-tokyo/chematic@1.3.4` was run in the Safari
application on a physical Mac and compared with Node on the same package
files. Every check matched exactly.

| Item | Value |
| --- | --- |
| Package | `@kent-tokyo/chematic@1.3.4`, registry tarball, sha512 integrity verified |
| WASM / JS SHA-256 | `c17a185b…c7b788` / `595aeb52…ef04eb` (full values in `result.json`) |
| Host | Apple M4, macOS 27.0.1 (26A434) |
| Browser | Safari 27.0.1, WebKit 605.1.15 (application, not Playwright WebKit) |
| Reference | Node v24.5.0 on the same host and files |
| Result | pass; 0 mismatched checks; init 82 ms, checks 50 ms |

`scripts/diagnostics/safari_published_wasm.py` downloads the tarball, serves
it from 127.0.0.1 under a CSP that allows only same-origin scripts and
`wasm-unsafe-eval`, opens the page with `open -a Safari`, and receives the
results the page posts back. `published_wasm_checks.mjs` holds the checks:
SMILES parsing, formula, weight and canonical SMILES; a five-row canonical
batch with one rejected row; an InChIKey; ECFP4 Tanimoto; a SMARTS match; the
SHA-256 of an ETKDG conformer and of a depiction grid SVG; XTC/TRR/DCD write
and read-back (file bytes hashed); the DCD rotated-cell refusal; and a Cube
isosurface with mesh metrics. All values are computed inside WebAssembly, so
they must be identical across engines; the record requires exact equality.
The same page also passed in headless Chromium on Linux.

`result.json` stores the Safari results and the Node reference. The Node
reference block was reconstructed from the identical cloud run of the same
package files (same hashes); the Mac run compared both sets and reported no
mismatch.

## Findings and limits

- This covers one Safari version on one Mac. iPhone/iPad Safari and other
  physical devices are still unverified.
- `inchi_from_smiles` / `inchikey_from_smiles` in the WASM package return the
  pure-Rust InChI-like string, which is not standard IUPAC InChI even though
  it starts with `InChI=1S/` (caffeine gives `JOIXJCDIBOFYFZ-CNEWAXESAN-N`;
  the standard key is `RYYVLZVUVIJVGH-UHFFFAOYSA-N`). Safari and Node agree;
  the issue is the binding, not the engine.

## Reproduce (macOS with Safari and Node 18+)

```sh
python3 scripts/diagnostics/safari_published_wasm.py --version 1.3.4 \
  --output /tmp/safari-published-wasm.json
```

`--no-open --host 0.0.0.0` prints a URL to open from another device on the
same network instead of launching Safari.
