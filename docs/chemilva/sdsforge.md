# Moving from sdsforge

The library is `chemilva-mhlw` (used directly; `chemilva` does not re-export it)
and the commands are `chemilva mhlw …` with the `mhlw` feature of
`chemilva-cli`. The feature is off by default. sdsforge itself is unchanged.

```bash
cargo run -p chemilva-cli --features mhlw -- mhlw validate -i tests/chemilva/mhlw/ethanol.json
```

```bash
cargo run -p chemilva-cli --features mhlw -- mhlw generate -i tests/chemilva/mhlw/single_substance_ethanol.yaml -o target/mhlw-demo --force
```

```rust
use chemilva_mhlw::{validate_typed, SdsRoot};

let sds: SdsRoot = serde_json::from_str("{}")?;
assert!(!validate_typed(&sds).is_empty());
```

| sdsforge | Chemilva |
|---|---|
| `sdsforge_core::*` | `chemilva_mhlw::*` |
| `sdsforge validate` / `generate` / `render` | `chemilva mhlw validate` / `generate` / `render` |
| `sdsforge to-json` / `assist` | `chemilva mhlw to-json` / `assist` |
| `sdsforge extract-text` / `detect-lang` | `chemilva mhlw extract-text` / `detect-lang` |

Exit statuses are those of sdsforge; the `validate` example above exits 1 because
the draft lacks most sections.

## Python

`import sdsforge` becomes `from chemilva import mhlw`, in a wheel built with
`--features mhlw` (see the [package README](https://github.com/kent-tokyo/chematic/blob/main/crates/chemilva-py/README.md)).

## Different from sdsforge

- More input formats and `render --to md|txt|xlsx`; see the
  [crate README](https://github.com/kent-tokyo/chematic/blob/main/crates/chemilva-mhlw/README.md#file-formats).
- PDF output and PDF text extraction use `harumi` 1.x instead of `harumi` 0.4
  and `pdf-extract`.
- DOCX is read and written by local code instead of `docx-rust` and `docx-rs`;
  HTML is read with `html5ever` instead of `scraper`.
- `eval-corpus` falls back to a bundled copy of the quality-check script (it
  needs `python3`); sdsforge graded every file A when the script was missing.
  Ties in `failures_by_rule.csv` are sorted by rule name.
- Fixed while porting: an unparseable LLM response is no longer written to
  `/tmp`; private IPv6 URL hosts are blocked; deleting two invalid H/P codes in
  `--correct` no longer removes a valid one. `SdsError`, `InputFormat`,
  `SourceCountry` and `Language` are `#[non_exhaustive]`.
- Rendered output keeps what `sdsforge` dropped or changed: nested values such
  as CAS numbers and concentrations in HTML and PDF, several CAS numbers and
  comparison symbols in DOCX, and a requested `--lang` for DOCX. HTML and PDF
  label fields in the output language, and a template with an unclosed `{{` is
  left as it is.
- DOCX input also reads table rows (as tab-separated lines), tabs, line breaks,
  simple fields, tracked insertions and every run of a hyperlink, which
  `sdsforge` skipped.
- A correction excerpt is no longer cut inside a character. URL input refuses
  error and redirect responses, and URL and PDF vision results are normalized
  like file input (CAS lists split, Section 2 always present).
- Only the wording of the ZIP error for a damaged file differs otherwise.

## Not ported

- The desktop GUI, REST server and `sdsconv` compatibility crates.
- The corpus files.
- The deprecated `to-docx`, `to-html` and `to-pdf` aliases (use `render --to`).
- The settings file: pass `--api-key` or set the provider's environment variable.
  A `.env` file is not read.
- Batch progress bars.
- chematic SMILES normalization: `generate --enrich` leaves PubChem structures
  un-normalized.

## How equivalence was checked

`scripts/checks/check_chemilva_mhlw_parity.py` records 96 cases from the
original binary, with a local stub in place of the LLM, and compares
`chemilva mhlw` with them: exit status, stdout, stderr and output files (DOCX
by unzipped entries). Deliberate differences are in
`tests/chemilva/mhlw-intended.json`. PDF cases run with `--pdf` on the
recording machine only. A real LLM provider, URL input and PubChem were not run.
