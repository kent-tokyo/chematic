# BigSMILES polymers

[BigSMILES](https://doi.org/10.1021/acscentsci.9b00476) (Lin et al., 2019)
writes a polymer as SMILES with a *stochastic object* in braces:
`CC{[>][<]CC(C)[>][<]}CC(C)=C` is polypropylene with two end groups.
Bonding descriptors (`[$]`, `[<]`, `[>]`, optionally indexed as `[$1]`)
mark where repeat units bond to each other.

chematic reads and writes the common linear case and converts it to the
CTfile `SRU` S-group, the polymer representation MOL/SDF, CDXML and RDKit
(MOL blocks and CXSMILES `Sg:n`) use. RDKit 2026.09.3 has no BigSMILES
reader or writer.

## Python

```python
import chematic

pp = chematic.AnnotatedMol.from_bigsmiles("CC{[>][<]CC(C)[>][<]}CC(C)=C")
pp.sgroups()                      # one SRU over the CC(C) repeat unit
molblock, omitted = pp.to_molblock(v3000=True)   # ... SRU ... CONNECT=HT
pp.to_bigsmiles()                 # 'C(C){[>][<]CC(C)[>][<]}CC(C)=C'

pe = chematic.AnnotatedMol.from_bigsmiles("{[$]CC[$]}")   # * ends
```

Any `AnnotatedMol` with one `SRU` S-group, for example one read from a MOL
block, can be written with `to_bigsmiles()`.

## Rust

```rust
use chematic_mol::{parse_bigsmiles, read_bigsmiles, write_bigsmiles};

let parsed = parse_bigsmiles("{[$]CC[$],[$]CC(C)[$]}")?;
assert_eq!(parsed.repeat_units.len(), 2);
let doc = read_bigsmiles("{[$]CC[$]}")?;                   // homopolymer -> SRU
let cop = read_bigsmiles("{[$]CC[$],[$]CC(C)[$]}")?;       // copolymer -> COP + 2 SRU
let text = write_bigsmiles(&cop)?;
```

## What is supported

- `parse_bigsmiles`: one stochastic object with any number of repeat units,
  end groups after `;`, terminal descriptors (including `[]`), and SMILES
  before and after the braces.
- `read_bigsmiles` / `from_bigsmiles`: one repeat unit with two bonding
  descriptors that bond to each other (`[$]`/`[$]` or `[<]`/`[>]`, same
  index). The result has one `SRU` S-group with `LABEL=n` and `CONNECT=HT`
  (`<`/`>`) or `CONNECT=EU` (`$`); the crossing bonds are the S-group's
  bonds. A missing end group becomes a `*` atom. The repeat unit faces the
  left end through the descriptor the left terminal descriptor pairs with,
  or the first-written one.
- Copolymers (several repeat units, each with two descriptors): the units
  are written once each, in the order given, as one chain; each unit faces
  the previous one through the descriptor that bonds to it (a `[>]CC(Cl)[<]`
  unit after a `[<]...[>]` unit is turned round). The result has a `COP`
  S-group with `SUBTYPE=RAN` (`M  SST` in V2000) over all unit atoms, whose
  crossing bonds are the two ends, and one child `SRU` per unit
  (`PARENT` = the COP, its own two crossing bonds and `CONNECT`). A
  BigSMILES stochastic object does not fix the sequence, so the order of the
  drawn units carries no meaning beyond the written order.
- `write_bigsmiles` / `to_bigsmiles`: a molecule with exactly one `SRU`
  S-group, or one `COP` (`SUBTYPE` `RAN` or absent) whose child `SRU`s
  split its atoms into a chain, every SRU with two single crossing bonds
  and nothing outside the chain. All units must share one `CONNECT` (`EU`
  writes `[$]`, `HT` writes `[<]`/`[>]`). The head crossing bond is the one
  named by `XBHEAD`, else the lower bond index. `*` atoms on the crossing
  bonds mean no end group.

```python
cop = chematic.AnnotatedMol.from_bigsmiles("CC{[$]CC[$],[$]CC(C)[$]}CO")
[g[0] for g in cop.sgroups]       # ['COP', 'SRU', 'SRU']
block, _ = cop.to_molblock(v3000=True)
chematic.AnnotatedMol.from_molblock(block).to_bigsmiles()
# 'C(C){[$]CC[$],[$]CC(C)[$]}CO'
```

Refused with an error rather than approximated: several or nested
stochastic objects, ladder descriptors, end groups inside the braces when
converting, units that cannot bond to their neighbours (`[<]...[>]` next to
`[$]...[$]`), alternating or block copolymers (`SUBTYPE` `ALT`/`BLO`)
when writing, descriptor bonds other than single, stereo on the atoms of the
bonds that join a repeat unit to its neighbours, and atom classes 900 and
above (reserved internally).

## Validation

Unit tests round-trip polyethylene, polypropylene, PEG, polystyrene,
PVC, nylon-6,6, PMMA and a PET with end groups through the writer, and read
SRU MOL blocks written by RDKit 2026.09.3. MOL blocks written from the
BigSMILES of five polymers are read by RDKit 2026.09.3 with the same SRU
atoms and crossing bonds.

Copolymers (`scripts/validation/bigsmiles_copolymer_rdkit.py`, 2026-12-11,
RDKit 2026.09.3): for ten BigSMILES strings (nine copolymers with two or
three units, `$` and `<`/`>` descriptors, end groups, a unit written
tail-first, plus one homopolymer), RDKit reads the V2000 and V3000 MOL
blocks chematic writes with the same S-group types, atoms, crossing bonds,
`PARENT`, `CONNECT` and `SUBTYPE`; the V3000 block RDKit writes back is read
by chematic and written as BigSMILES that describes the same molecule and
S-groups (10/10).
