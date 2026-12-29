# Chemilva

SDS, GHS, chemical regulation and mixture checks are in
[Chemilva](https://github.com/kent-tokyo/chemilva), which is developed in its
own repository. chematic 1.4.0 removed the entry points it still kept for them.

| Removed from chematic | Use |
|---|---|
| Rust crates `chematic-sds`, `-ghs`, `-regulatory`; `chematic` features `sds`, `ghs`, `regulatory` | `chemilva-sds`, `-ghs`, `-regulatory`, or `chemilva` |
| Python `chematic.sds`, `.ghs`, `.regulatory` | `chemilva.sds`, `.ghs`, `.regulatory` |
| CLI `chematic sds`, `ghs`, `regulatory`, `mixture` | the same commands of `chemilva` |
| WASM features `sds`, `ghs`, `regulatory` (never in the npm package) | no Chemilva WASM package yet |

The published `chematic-sds`, `-ghs` and `-regulatory` crates stay on crates.io
but get no new versions. See
[Moving from chematic to Chemilva](https://github.com/kent-tokyo/chemilva/blob/master/docs/chemilva/migration.md).
