# Moving from chematic to Chemilva

Existing code keeps working. The old crates, features, commands, Python modules
and WASM exports remain, and old and new Rust paths name the same types.

| Existing | Chemilva |
|---|---|
| `chematic_regulatory::*` | `chemilva_regulatory::*` or `chemilva::regulatory::*` |
| `chematic_ghs::*` | `chemilva_ghs::*` or `chemilva::ghs::*` |
| `chematic_sds::*` | `chemilva_sds::*` or `chemilva::sds::*` |
| `Date`, `Source`, `Identifier`, `Error` in those crates | also `chemilva_core::*` |
| `chematic` features `regulatory`, `ghs`, `sds`, `full` | unchanged (or depend on `chemilva`) |
| `chematic sds` / `ghs` / `regulatory` / `mixture` | `chemilva sds` / `ghs` / `regulatory` / `mixture` |
| `from chematic import sds, ghs, regulatory` | `from chemilva import sds, ghs, regulatory` |
| `chematic.regulatory.evaluate_mixture` | `chemilva.evaluate_mixture` (also `chemilva.regulatory.evaluate_mixture`) |
| WASM `sds_*`, `ghs_*`, `regulatory_*`, `mixture_evaluate_json` | unchanged; no separate Chemilva WASM package yet |

New only in Chemilva: `chemilva sds --detailed` and
`chemilva.sds.validate_detailed`. `Document::validate_detailed()` in Rust is
also visible through the `chematic_sds` path, because it is the same type.

Arguments, standard input, JSON output and exit statuses of the four commands
are identical in both; only the program name in messages differs.

Two results differ from chematic 1.3.16 (chematic 1.3.17 has the same two
fixes), through both the old and new names:

- A composition declared complete with no component fails
  (`empty_composition`); an empty partial one is a warning.
- A date after the regulatory data was last verified is answered from the last
  edition and carries `outside_snapshot_period` (mixture rules:
  `outside_verified_rule_period`, never `applicable` or `not_applicable`).

Python: the two packages can be installed separately or together. Their classes
are distinct objects, so do not mix a `chematic` catalog with `chemilva` calls.
