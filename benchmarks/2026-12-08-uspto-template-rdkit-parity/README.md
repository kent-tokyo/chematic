# USPTO-50k reaction templates: chematic vs RDKit RunReactants (2026-12-08)

Product parity of `chematic.run_smirks_checked(..., rdkit_compat=True)` with
RDKit 2026.09.3 `RunReactants` on real reaction templates: the 50,016
USPTO-50k reactions with rdchiral-style retro templates from ml-jku/mhn-react
(see [PROTOCOL.md](PROTOCOL.md) for the pinned file). Harness:
`scripts/validation/uspto_template_rdkit_parity.py`.

Lanes: each retro template on its own product (`retro_self`), on 5 other
products (`retro_cross`), and the template turned around on its own
reactants in every reactant order (`forward_self`). Products are compared
as sets of RDKit-sanitized canonical SMILES.

## Development: train split (40,008 rows, cloud host)

| lane | applications | exact | both no product (chematic typed refusal) | RDKit order-dependent (#9691) | differ / chematic-only refusal |
|---|---:|---:|---:|---:|---:|
| retro_self | 39,996 | 39,948 | 48 | 0 | **0** |
| retro_cross | 199,980 | 199,852 | 128 | 0 | **0** |
| forward_self | 68,404 | 68,401 | 1 | 2 | **0** |

On chematic 1.3.3 (main before this change) the same run had 24 `differ`
and 1 `chematic_refused` in `retro_self` and 1 `differ` in `forward_self`.
Fixed here:

- `[C@@;H0;D4;+0:5]` in a product template (normalized to `[C@@H0+0:5]`)
  was read as a stereocentre with an implicit H, inverting 6 created or
  inverted centres.
- A product template's `/` `\` lost to direction markers carried over from
  the reactant onto the same double bond (15 E/Z flips); RDKit's matcher
  also ignores reactant-template `/` `\`, which chematic refused as
  `ez_reactant_template_semantics`.
- A ring-fusion atom with two ring closures: RDKit orders those bonds by
  ring number, which chematic's SMILES parser records; the profile now uses
  it instead of refusing (`ambiguous_stereo_bond_order`).
- A template `\` shared by a new C=C and an azide N=N was removed when the
  N=N's (unspecified) E/Z was reset, dropping the C=C's E/Z.

The 2 `rdkit_reactant_order_dependent` rows: RDKit resets an unspecified
product double bond only during its first reactant pass, so with the alkene
in the second template slot it keeps the reactant's E/Z and with it first
it does not; chematic gives the order-independent answer
([dev-train.json](dev-train.json) lists both rows).

The fuzz lane (`smirks_property_fuzz.py --seed 754`) is unchanged by these
fixes.

## Unseen: test split (pre-registered)

See [PROTOCOL.md](PROTOCOL.md). Result: **met** (workflow run
[48055552051](https://github.com/kent-tokyo/chematic/actions/runs/48055552051),
commit 304ba4db, RDKit 2026.09.3, test split rows 0-5006):

| Lane | exact | both_none_refused | chematic_refused | differ |
|---|---:|---:|---:|---:|
| retro_self | 5,000 | 7 | 0 | 0 |
| retro_cross | 25,024 | 11 | 0 | 0 |
| forward_self | 8,578 | 0 | 0 | 0 |

38,620 template applications, 0 differ, 0 chematic-only refusals, 0 RDKit
defects needed. All 18 both-none rows are product valence failures that RDKit
also rejects (no products). 32 forward templates were skipped by the
pre-registered slot-count rule.
