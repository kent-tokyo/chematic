# Chemilva

Chemilva (SDS, GHS, chemical regulation and mixture checks) is developed in
[kent-tokyo/chemilva](https://github.com/kent-tokyo/chemilva). Its code, data and documents were in this repository
until 0.1.0.

chematic still accepts the old names on top of the published Chemilva crates, but
they are deprecated, get no new features and will be removed in a future release:
the `chematic-regulatory`, `-ghs` and `-sds` crates, the `sds`, `ghs`,
`regulatory` and `mixture` commands, the Python modules and the WASM exports.
See [Moving from chematic to Chemilva](https://github.com/kent-tokyo/chemilva/blob/master/docs/chemilva/migration.md).

| Surface | Deprecated | Use | Notice |
|---|---|---|---|
| Rust | `chematic-sds`, `-ghs`, `-regulatory`; `chematic` features `sds`, `ghs`, `regulatory` | `chemilva-sds`, `-ghs`, `-regulatory`, or `chemilva` | documentation only |
| Python | `chematic.sds`, `.ghs`, `.regulatory` | `chemilva.sds`, `.ghs`, `.regulatory` | `DeprecationWarning` on use |
| CLI | `chematic sds`, `ghs`, `regulatory`, `mixture` | the same commands of `chemilva` | one line on stderr; stdout and exit status unchanged |
| WASM (opt-in features, not in the npm package) | `sds_*`, `ghs_*`, `regulatory_*`, `mixture_evaluate_json` | no Chemilva WASM package yet | documentation only |
