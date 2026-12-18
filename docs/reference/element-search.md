# Element searches in the CLI and MCP

[日本語](element-search-ja.md) · [中文](element-search-zh.md)

In Python, find group 17 elements with melting points from 170 K through
300 K (both bounds are inclusive):

```python
from chematic import elements

matches = elements.search(group=17, ranges={"melting_point_k": (170, 300)})
print([(e.atomic_number, e.symbol) for e in matches])
# [(17, 'Cl'), (35, 'Br')]
```

Use `None` for an open bound. `(None, None)` requires a known value, and
missing values never match. See the [WASM reference](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-wasm/README.md#element-properties)
for the optional `elements` feature and its JSON search interface.

The `element-search` CLI command returns matching atomic numbers and symbols
in atomic-number order. All supplied conditions are combined. For example:

```sh
chematic element-search --group 17 --range melting_point_k:170:300
```

`--period`, `--group`, `--block`, `--category`, and
`--min-electronegativity` are optional. Use `--range FIELD:MIN:MAX` more than
once to combine ranges; an empty bound is open, and `FIELD::` requires a known
value. Bounds are inclusive. Unknown properties, malformed ranges and block
names are rejected. Valid `u8` period or group values outside the periodic
table and reversed or non-finite ranges return no matches.

MCP exposes the same search as `search_elements`:

```json
{"group":17,"ranges":{"melting_point_k":{"min":170,"max":300}}}
```

The tool returns `{"results":[{"atomic_number":17,"symbol":"Cl"},...]}`.
Ranges may omit either bound, or use null for an open bound; an empty object
requires a known property. Unknown fields and malformed types are invalid
arguments. A category has at most 64 characters in MCP. Block names are
case-insensitive `s`, `p`, `d`, or `f` under the La/Ac group-3 layout.

Range fields are `electronegativity` (Pauling), `atomic_radius_pm` (van der
Waals radius), `ionization_energy_ev`, `electron_affinity_ev`,
`melting_point_k`, `boiling_point_k`, and `density_g_cm3`. Missing values
never match a range or a minimum electronegativity. These are PubChem snapshot
values; measurement conditions and source limitations are described in
[`chematic-elements`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-elements/README.md).
