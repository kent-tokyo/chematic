# Upgrading from an older chematic

For most code, upgrading from 0.1.x, 0.4.x or 1.0.x/1.1.x is a manifest change:

```toml
[dependencies]
chematic = { version = "1.4", features = ["smiles", "chem", "threed"] }
```

chematic needs Rust 1.88 or newer.

## Result stability

From 1.4.2, a patch release does not change a default result.
The one exception is a fix for output that breaks a specification (SMILES,
InChI, CIP and the like), and it is listed here and in the changelog. Changes of
definition, such as following another RDKit default, wait for a minor release.

CI checks this on a fixed set of 1,122 molecules, including salts, isotopes,
stereoisomers, tautomers and metal complexes
(`scripts/generators/default_results.py`): canonical SMILES, InChIKey,
descriptors, parents, tautomers and fingerprints. A changed value fails the build
unless it is recorded together with its reason. The set is a sample, not a proof
that no other molecule changes.

## Checking stored values

From 1.4.2:

```sh
python -m chematic.upgrade check data.csv --tpsa-column tpsa \
    --canonical-column canonical_smiles --output report.csv
python -m chematic.upgrade rebuild-index data.csv --output library.cidx
```

`check` also takes `--mw-column`, `--logp-column`, `--sa-column`,
`--inchikey-column`, `--tautomer-column`, `--fragment-parent-column` and
`--charge-parent-column`. It marks a row whose stored value is what the previous
default gave, and does not change the input.

`chematic.upgrade.profile("1.4.0")` returns the calls that reproduce 1.4.0's
TPSA, tautomer, parents and `generate_3d`. `profile("1.4.1")` is empty: 1.4.2
changed no default, except that `generate_3d` now embeds some molecules that
1.4.1 passed to DREIDING. `chematic.upgrade.NOT_REPRODUCIBLE`
lists what no call gives back.

`canonical_tautomer`, `fragment_parent` and `charge_parent` use chematic's own
rules where RDKit's algorithm cannot handle a molecule. The
`..._with_report()` form of each says which ran and why;
`canonical_tautomer_checked()` and the `rdkit_*_parent()` methods raise instead.

## Changes that can stop the build

Public enums are exhaustive, so a `match` on one needs a `_ =>` arm after new
variants are added:

| Since | Enum | New variants include |
|---|---|---|
| 0.4.29 | `Chirality` | `SquarePlanar`, `SquarePlanarUnnumbered`, `TrigonalBipyramidal` |
| 0.4.29 | `CipCode` | `LowerR`, `LowerS` |
| 0.4.29 | `SmilesError`, `MolParseError`, `CifError`, `XyzError` | resource-limit and input-validation errors |
| 1.0.37 | `SmilesError`, `RGroupError`, `Chirality` | `InvalidValence`, `Canonicalization`, `SquarePlanarUnnumbered` |

Also since 0.4.29:

- Some structs gained fields (for example `McsConfig`, `ReactionFingerprint`,
  `SdfRecord`). In struct literals, add `..Default::default()` where the type
  implements it.
- Do not rely on the numeric value of an enum variant (`as u8`); several changed.
- `spectrophores` was removed from `chematic-3d`.

## 1.4.0 to 1.4.1

The API stays compatible, but results change for the same input. Every row below
applies as soon as `cargo update` or `pip install -U` picks up 1.4.1.

| Before | After |
|---|---|
| Fingerprints of SDF or Kekulé input depend on how the rings are written | Same as from aromatic SMILES; [recompute stored ones](fingerprint-compatibility.md) |
| Saved indexes of `ecfp4`, `ecfp6`, `ecfp4_chiral`, `fcfp4`, `topo_path` | Refused; rebuild from the structures |
| `find_mcs*` treats a Kekulé ring as non-aromatic | Perceives it as aromatic |
| `tpsa` and `tpsa_per_atom` include S and P | N and O only, like RDKit's default; the old value is `tpsa_including_s_and_p` |
| `@` and `/` in a SMARTS query are ignored | They must agree with the molecule; `use_chirality=False` or `MatchConfig::ignoring_stereo()` ignores them |
| Rust `find_mcs*`: bonds of equal order, atoms first | RDKit's defaults; the old search is `find_mcs_order_exact_checked` |
| WASM `standardize_smiles` returns the neutralized largest fragment | Same as Python `Mol.standardize()`: all fragments, canonical tautomer; for the old steps use `standardize_smiles_report_json(smiles, true, true, false, false)` |
| Python `Mol.generate_3d()` returns DREIDING coordinates | ETKDG coordinates with the right stereo; the old method is `generate_3d_dreiding()` |
| MCP `generate_3d`, WASM `generate_3d_coords_json` and `generate_3d_pdb` use rough placement | ETKDG as well; the old WASM coordinates are `generate_3d_dreiding_coords_json` |
| `canonical_tautomer`, `fragment_parent`, `charge_parent` use chematic's own rules | RDKit's results; the old ones are `native_canonical_tautomer`, `native_fragment_parent`, `native_charge_parent` |
| `mw` ignores isotope labels | Uses the mass of the labelled isotope |
| `C/C(\F)=C/F` (both substituents on one side) is read as Z | Parse error |
| WASM `enumerate_stereo_isomers_json` varies carbon centres only | Also N, S, P centres and double bonds, like Python |
| `rdkit_compat` `MolToSmiles`, `CanonSmiles`, `GetSmiles`, `SmilesWriter`, `TDTWriter` write chematic's spelling | RDKit's spelling; the old one is `mol._mol.smiles` |

## 1.3 to 1.4

1.4.0 contains breaking changes. Update code that does any of the following.

| Before | After |
|---|---|
| `Mol.sa_score` as a rough score | `Mol.sa_score` is RDKit's value; the old numbers are `Mol.approximate_sa_score` |
| Rust / WASM `sa_score` | `approximate_sa_score` (Rust: `rdkit_sa_score` for RDKit's value) |
| `rdkit_compat` Morgan with chematic bits | RDKit's bits; recompute stored fingerprints. `Mol.ecfp4()` is unchanged |
| Rust `assign_cip` returning `CipAssignment` | returns `CipModeAssignment` (accurate); `assign_cip_legacy` keeps the old engine |
| WASM `cip_assignments_json` (old engine) | accurate engine; `cip_assignments_legacy_json` for the old one |
| `cip_stereo(mode="legacy")` | removed; use the default |
| `match` on a public error enum | add a `_ =>` arm (all error enums are `#[non_exhaustive]`) |
| `total_hcount`, `Chirality::is_allene`, `generate_and_minimize_uff`, feature `compress-patterns` | removed (`implicit_hcount`, `Chirality` variants, `minimize_uff`) |

The SDS, GHS, regulatory and mixture entry points moved to
[Chemilva](../chemilva/README.md) (see the changelog).

### Stored values

[`examples/upgrade_to_1_4.py`](https://github.com/kent-tokyo/chematic/blob/main/examples/upgrade_to_1_4.py)
reads a CSV of stored results and reports the rows whose SA score or canonical
SMILES differ now, with the new value. It does not change the input.

```sh
python examples/upgrade_to_1_4.py data.csv --sa-column sa_score \
    --canonical-column canonical_smiles --output report.csv
```

Canonical SMILES differs for two groups of molecules: those with a chiral S, Se,
P or As centre (below), and a few with an exocyclic E/Z double bond next to a
small ring, whose two input spellings used to give two different strings.

From 1.4.1, `chematic.fingerprint_spec(name, ...)` returns
every setting of a fingerprint as a JSON-serialisable dictionary. Store it with
the bits and compare only fingerprints whose dictionaries are equal. It tells
`Mol.ecfp4()` apart from the `rdkit_compat` Morgan functions
(`"rdkit_morgan"`), which `fingerprint_version` alone does not.

## Values that changed

Descriptor values follow RDKit more closely than old releases did. Compare
stored values again after upgrading.

| Molecule | Property | 0.1.94 | 1.3 |
|---|---|---:|---:|
| sodium acetate | TPSA | 26.30 | 40.13 |
| sodium acetate | LogP | 0.0138 | -4.2398 |
| caffeine | LogP | -0.9401 | -1.0293 |
| ibuprofen | LogP | 3.0894 | 3.0732 |

The 1.3 values equal RDKit 2026.09.3.

Canonical SMILES from 1.4.0 does not start at a stereocentre with a lone pair
(`[S@](=O)(c1ccccc1)C`), because other toolkits read that as the mirror image.
Recompute stored canonical strings of molecules with chiral S, Se, P or As
centres, and any keys derived from them, before comparing them with new output.

Canonical SMILES and InChIKeys also change between releases when stereo or
aromaticity handling is fixed (see the [changelog](changelog.md)). Do not
compare strings written by different versions: canonicalize both again.
For database lookup use standard InChI (feature `native-inchi`); the pure-Rust
`approximate_inchi` identifiers are not standard.

## How API compatibility is checked

Each pull request is checked against the previous release:

- Rust: `cargo-semver-checks` on every changed public crate, as a patch
  release, so a removed or changed public item fails.
- Python and WASM: `scripts/checks/check_binding_api_compat.py` fails when a
  public name is removed or a Python argument becomes required. It does not
  check types or behaviour.

Neither check covers output values: see "Values that changed" above.

## Pinning a version

`chematic = "=1.0.9"` pins only the facade crate: its internal dependencies use
caret requirements, so without a `Cargo.lock` they resolve to the newest
release. Pinning one inner crate (for example `chematic-smiles = "=1.0.9"`)
can mix it with a newer `chematic-core` and fail to build. Commit `Cargo.lock`
to pin a working set.

## Recommended calls today

| Task | Older pattern | Now |
|---|---|---|
| 3D structure | `generate_coords` then `minimize_mmff94` | `add_hydrogens`, `rdkit_embed_multiple_confs_mmff`, check `status` |
| Many SMARTS against many molecules | one `find_matches` per pair | `smarts::SmartsSet` |
| 2D drawing with stereo | `compute_layout` + `render_svg` | `mol::stereo_depiction::with_stereo_depiction` |
| Database identifier | `inchi` / `inchi_key` | `standard_inchi` / `standard_inchi_key` |

`minimize_mmff94` in releases up to 1.3.11 returns stretched bonds. Use a later
release, or the embedding call above.
