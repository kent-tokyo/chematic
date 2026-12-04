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

let parsed = parse_bigsmiles("{[$]CC[$],[$]CC(C)[$]}")?;  // copolymer: parsed
assert_eq!(parsed.repeat_units.len(), 2);
let doc = read_bigsmiles("{[$]CC[$]}")?;                   // homopolymer -> SRU
let text = write_bigsmiles(&doc)?;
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
- `write_bigsmiles` / `to_bigsmiles`: a molecule with exactly one S-group,
  an `SRU` with two single crossing bonds and nothing outside the chain.
  The head crossing bond is the one named by `XBHEAD`, else the lower bond
  index. `*` atoms on the crossing bonds mean no end group.

Refused with an error rather than approximated: several or nested
stochastic objects, ladder descriptors, copolymers and end groups inside the
braces when converting, descriptor bonds other than single, stereo on the
atoms of the bonds that join the repeat unit to its neighbours, and atom
classes 900 and above (reserved internally).

## Validation

Unit tests round-trip polyethylene, polypropylene, PEG, polystyrene,
PVC, nylon-6,6, PMMA and a PET with end groups through the writer, and read
SRU MOL blocks written by RDKit 2026.09.3. MOL blocks written from the
BigSMILES of five polymers are read by RDKit 2026.09.3 with the same SRU
atoms and crossing bonds.
