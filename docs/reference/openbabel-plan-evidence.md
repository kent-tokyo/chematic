# Original format expansion: API and test evidence

This index covers the original six new formats and the PubChem JSON writer.
The inventory includes other additions, which are not covered by this table.
Rust entry points below are exported by `chematic_mol`; format references
describe the supported subset and language-binding names. Tests show exercised
cases, not blanket compatibility with each external format.

| Open Babel IDs | Rust entry points | Fixed Rust tests and scope |
|---|---|---|
| `qcin` | `parse_qchem_input`, `write_qchem_input` | [Q-Chem contract](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-mol/tests/qchem_input_contract.rs); [input implementation tests](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-mol/src/qchem_input.rs). Open Babel lists writing only. |
| `adf` | `parse_adf_input`, `write_adf_input`, `write_openbabel_adf` | [ADF input contract](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-mol/tests/adf_input_contract.rs); the Open Babel profile and general ADF ATOMS profile are distinct. |
| `mp` | `write_molpro_geometry` | [Geometry contract](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-mol/tests/quantum_geometry_contract.rs); geometry input only, not an arbitrary Molpro deck. |
| `jin` | `parse_jaguar_input`, `write_jaguar_input` | [Geometry contract](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-mol/tests/quantum_geometry_contract.rs); single Cartesian structure. |
| `cmlr` | `parse_cml_reaction`, `write_cml_reaction`, plus geometry variants | [CML Reaction contract](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-mol/tests/cml_reaction_contract.rs); [supported subset and RXN conversion](cml-reaction.md). Open Babel reaction interoperability is unresolved. |
| `MDFF`, `POSFF`, `CONTFF` | `parse_mdff`, `write_mdff`, plus `_with_ions` and labeled variants | [MDFF contract](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-mol/tests/mdff_contract.rs) includes a skew cell and type order; [labeled contract](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-mol/tests/mdff_labeled_contract.rs) retains non-element types and extra columns; [companion-file limits](mdff.md). |
| `pcjson` | `parse_pubchem_json`, `write_pubchem_json` | [PubChem writer contract](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-mol/tests/pubchem_json_write_contract.rs) includes two conformers in one coordinate set using a synthetic copy of a PubChem stereo record; [multi-set test](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-mol/src/pubchem_json/tests.rs). Writes coordinates into retained source, rather than building arbitrary records. |

Python and WASM entry points are format-specific. The binding implementations
are in [`chematic-py/src/formats`](https://github.com/kent-tokyo/chematic/tree/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-py/src/formats) and
[`chematic-wasm/src`](https://github.com/kent-tokyo/chematic/tree/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-wasm/src); focused tests are in
[`chematic-py/tests`](https://github.com/kent-tokyo/chematic/tree/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-py/tests) and
[`chematic-wasm/tests`](https://github.com/kent-tokyo/chematic/tree/b077d1e77c21a3d2710010c89b77f3b85380c17c/crates/chematic-wasm/tests). The
[capability matrix](format-capabilities.md) and format-specific references
state which binding operations are exposed. In particular, a Rust test alone
does not establish a Python or WASM behavior.
