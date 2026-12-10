# CIF → complete molecules: COD unseen-set result

Run: Actions run 48602654920, source 3656c568 (`cif_molecules` as merged in
#1884, harness with the per-file limit from the protocol amendment), Open
Babel 3.2.1 through its Python package, RDKit 2026.09.3. 1000 of 1000 ids
downloaded.

| | result | expectation | met |
|---|---:|---|---|
| files read | 996 / 1000 | | |
| over the 120 s limit | 3 (4126360, 4128720, 4129420) | no crash | **no** |
| other errors | 1 (7205040: no coordinate loop) | typed error | yes |
| files with an extended component | 277 | | |
| moiety agreement | 285 / 416 = 68.5 % | ≥ 90 % | **no** |
| every molecule sanitises in RDKit | 923 / 996 = 92.7 % | ≥ 99 % | **no** |
| Open Babel moiety agreement | 153 / 416 = 36.8 % (69 unreadable) | chematic not lower | yes |
| fragment sets equal to Open Babel | 200 / 591 | information | |

Expectations 1-3 are missed. The development set (101 small, mostly ordered
organic crystals) did not represent this set, which is rich in
organometallics, solvates and disorder.

## Misses by cause (post hoc reading of the 131 moiety differences)

| cause | files |
|---|---:|
| extra fragments: disordered parts or solvent left as radicals / H–H pieces | 54 |
| the CIF moiety names a salt or complex as one formula where chematic gives cation and anion (or ligand) separately | 37 |
| moiety formula given per asymmetric-unit fraction (chematic's molecule is a whole multiple) | 19 |
| same elements, different partition (metal–ligand or cation–anion contacts bonded differently) | 15 |
| elements missing or extra | 7 |
| fewer fragments than the moiety | 3 |

Only the first and last two rows are clear chematic errors; the salt and
per-fraction rows follow conventions of the moiety field. Of the 72 listed
RDKit failures, 39 contain a metal or metalloid (bonds to the metal
perceived as covalent bonds that exceed valence); the rest are mostly the
same disorder fragments.

The three files over the limit are large cells; the periodic bond search
compares every atom pair.

This set is now consumed: later fixes are checked on a new unseen set.
