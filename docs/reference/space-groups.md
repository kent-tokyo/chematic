# Space groups

`chematic_mol::space_group` (Python `chematic.space_group`) maps a
Hermann-Mauguin name, an International Tables number or a Hall symbol to a
space-group setting and its full list of symmetry operations.

```python
import chematic

sg = chematic.space_group("P2(1)/c")
sg["number"], sg["xhm"], sg["hall"]   # 14, 'P 1 21/c 1', '-P 2ybc'
sg["operations"]                      # ['x,y,z', '-x,y+1/2,-z+1/2', '-x,-y,-z', 'x,-y+1/2,z+1/2']
chematic.space_group(number=225)["hm"]          # 'F m -3 m'
chematic.space_group(hall="P 61 2 (0 0 -1)")    # any valid Hall symbol
```

```rust
use chematic_mol::space_group::{find_space_group, hall_symbol_operations};

let sg = find_space_group("P 21/c")?;
let ops = sg.operations(); // identity first
```

## Table

The table holds the 530 settings of International Tables Vol. B
(Table A1.4.2.7) and 34 common non-standard settings (centred `P 1`/`P -1`
cells, `C 2 2 2a`-style shifted origins, and the like), 564 in all. Each
entry has the IT number, full and short Hermann-Mauguin symbols, the setting
extension (`1`/`2` for origin choice, `H`/`R` for hexagonal or rhombohedral
axes) and the Hall symbol. Operations are generated from the Hall symbol
(S. R. Hall, Acta Cryst. A37 (1981) 517-525; lattice centring, inversion,
default axes, screw and glide translations, origin shift) and closed into
the full group.

## Lookup rules

- Names match with any spacing or case, as full (`P 1 21/c 1`), short
  (`P21/c`) or extended (`P n -3:2`, `R -3:H`) symbols, with underscores for
  spaces (`P_1_21/c_1`) and subscripts in parentheses (`P2(1)/c`).
- A name that fits several settings is refused with every candidate listed:
  the 24 groups with two origin choices (`P n -3`, `F d -3 m`, ...) when the
  origin is not stated, and the 7 rhombohedral groups when hexagonal versus
  rhombohedral axes are not stated.
- A number resolves only when it has a single standard setting (for
  example 221 or 225, but not 14).
- Hall symbols are looked up separately (`find_space_group_by_hall`), since
  some Hall symbols read like Hermann-Mauguin names of another group
  (`P 2` is `P 1 1 2` as a Hall symbol but `P 1 2 1` as a short name).

## CIF reading and writing

`cif_molecules` and `parse_cif_periodic_structure_with_space_group` apply
the operations a CIF lists. When it lists none, they take the operations of
the space group the CIF declares, in this order:

1. `_space_group_name_Hall` / `_symmetry_space_group_name_Hall`;
2. `_space_group_name_H-M_alt` / `_symmetry_space_group_name_H-M`;
3. `_space_group_IT_number` / `_symmetry_Int_Tables_number`, when the
   number has a single standard setting.

For the rhombohedral groups the cell decides: `a = b`, `alpha = beta = 90°`,
`gamma = 120°` selects hexagonal axes; `a = b = c` with equal non-right
angles selects rhombohedral axes; any other cell is refused. A declared IT
number that differs from the group named, or a Hall symbol whose operations
differ from those of the declared name, is refused. `cif_molecules` keeps
the earlier behaviour (refuse a non-P1 CIF without operations) with
`space_group_table = false`; `parse_cif_periodic_structure` and
`parse_cif_periodic_structure_with_options` are unchanged.

`write_cif_periodic_structure_with_space_group` writes a structure as the
asymmetric unit of a given setting: IT number, extended Hermann-Mauguin
name, Hall symbol and the full `_space_group_symop_operation_xyz` loop, then
the sites as given. It does not check that the sites form an asymmetric
unit of that group; it does not find symmetry in a full cell.

## Validation

- Every one of the 564 settings generates the same operation set as gemmi
  0.7.5 (`space_group/tests.rs` pins a hash of each gemmi operation list).
- The 530 standard settings also match spglib 2.8.0's database
  (`hall_number` 1-530), and each one's extended name resolves back to its
  own Hall symbol (`scripts/validation/space_group_table_vs_gemmi.py`,
  2026-12-11: 0 mismatches against either).
- For every setting, writing one general-position site with
  `write_cif_periodic_structure_with_space_group` and reading it back gives
  as many sites as the group has operations, both through the written
  operation list and through the declared Hall symbol alone.
- A COD file (9015328, `R -3 m:H`, 36 operations) gives the same cell and
  components with its operation list removed, from its Hall symbol or from
  its Hermann-Mauguin name alone.

## Not covered

Determining a structure's space group from coordinates (spglib's job),
Wyckoff positions, primitive/conventional cell conversion and Niggli
reduction remain out of scope; see [crystal scope](crystal_scope.md).
