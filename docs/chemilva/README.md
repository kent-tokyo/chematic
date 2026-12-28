# Chemilva

Chemilva (ケミルヴァ) checks SDS, GHS, chemical regulation and mixture
information: consistency, sources, basis dates, conditions and what is still
unconfirmed. It does not guarantee legal compliance, write SDS text or decide a
product classification from its ingredients. Missing evidence is reported as
unconfirmed. All standard checks run offline; the opt-in `mhlw` commands that
use an LLM or PubChem are listed in [Moving from sdsforge](sdsforge.md).

It lives in the chematic repository and Cargo workspace with its own version
(0.1.0).

| Crate | Owns |
|---|---|
| `chemilva-core` | `Date`, `Source`, `Identifier`, `Error` |
| `chemilva-regulatory` | lists, laws, screening, mixture evaluation, rule data |
| `chemilva-ghs` | published classifications and label evidence (no regulatory engine) |
| `chemilva-sds` | document model, validation, mixture export |
| `chemilva-mhlw` | MHLW-format SDS generation, conversion and rendering (from sdsforge; opt-in) |
| `chemilva-hs` | HS and Japanese statistical code tables for chapters 28, 29 and 38 (facade feature `hs`, not a default) |
| `chemilva` | re-exports of the above |
| `chemilva-cli` | the `chemilva` command |
| `chemilva-py` | the `chemilva` Python package (`chemilva-pybind`: shared bindings) |

Except `chemilva-mhlw`, they depend on `chematic-resolver` for CAS and name normalization and on
no molecular computation crate.

## Command line

```bash
cargo run -p chemilva-cli -- sds tests/chemilva/inputs/synthetic-sds.json
```

```bash
cargo run -p chemilva-cli -- sds tests/chemilva/inputs/synthetic-sds.json --detailed
```

```bash
cargo run -p chemilva-cli -- ghs --catalog tests/chemilva/inputs/synthetic-catalog.json --cas 9999999-99-5 --jurisdiction TEST --as-of 2026-12-27
```

```bash
cargo run -p chemilva-cli -- regulatory --cas 71-43-2 --as-of 2026-12-27
```

```bash
cargo run -p chemilva-cli -- mixture tests/chemilva/inputs/synthetic-mixture.json --rules tests/chemilva/inputs/synthetic-rules.json --as-of 2026-12-27
```

The `--detailed` example exits with status 3: the synthetic document has no
regulatory claim, so not every area could be evaluated.

```bash
cargo run -p chemilva-cli -- hs search methanol --as-of 2026-12-28
```

See [the crate README](https://github.com/kent-tokyo/chematic/blob/main/crates/chemilva-hs/README.md) for what a result means.

## Python

```python
from pathlib import Path
from chemilva import evaluate_mixture, ghs, regulatory, sds

inputs = Path("tests/chemilva/inputs")
document = (inputs / "synthetic-sds.json").read_text(encoding="utf-8")
assert sds.validate(document).consistent
assert sds.validate_detailed(document)["outcome"] == "needs_review"
catalog = ghs.Catalog((inputs / "synthetic-catalog.json").read_text(encoding="utf-8"))
assert catalog.lookup(cas="9999999-99-5", jurisdiction="TEST", as_of="2026-12-27").state == "found"
assert regulatory.lookup(cas="71-43-2", as_of="2026-12-27").status == "needs_review"
mixture = (inputs / "synthetic-mixture.json").read_text(encoding="utf-8")
rules = (inputs / "synthetic-rules.json").read_text(encoding="utf-8")
assert evaluate_mixture(mixture, as_of="2026-12-27", rules=rules)["assessments"][0]["status"] == "applicable"
```

## More

- [Migration from chematic](migration.md)
- [Moving from sdsforge](sdsforge.md)
- [Detailed SDS diagnostics](diagnostics.md)
- [Data sources](data-sources.md)
- [Release procedure](release.md)
- [Handoff notes](handoff.md)
