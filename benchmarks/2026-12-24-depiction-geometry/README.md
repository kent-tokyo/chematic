# 2D drawing geometry and E/Z read-back against RDKit and CoordGen (2026-12-24)

A third party measured `chematic-depict` 1.2.1 and found 57 of 100 declared
E/Z double bonds drawn wrong. Its script was not published, so this record uses
the criteria it described, in
[`depict_geometry_quality.py`](../../scripts/benchmarks/depict_geometry_quality.py),
on chematic 1.3.14 plus this change, RDKit 2026.09.3 and CoordGen. These are
development measurements on molecules that have been looked at, not an unseen
holdout. Raw numbers are in [`result.json`](result.json).

A drawing is *clean* when it has no atom clash, atom on a bond, bond crossing,
uneven bond lengths or distorted small ring.

| Set | chematic clean | RDKit clean | CoordGen clean | E/Z wrong (chematic / RDKit / CoordGen) |
|---|---:|---:|---:|---|
| 10,000 corpus molecules | 9,741 | 9,703 | 9,725 | 0 / 7 / 0 of 572 |
| 413 bridged or spiro molecules of that corpus | 183 | 175 | 169 | 0 / 7 / 0 of 54 |
| 1,260 synthetic E/Z molecules | 1,250 | 1,252 | 1,260 | 0 / 0 / 8 of 1,220 |
| 40 ring systems written for this test | 13 | 13 | 12 | none declared |
| 572 marked molecules with every hydrogen explicit | 376 | 338 | 442 | 0 / 0 / 0 of 572 |

E/Z is read back from each engine's coordinates with RDKit, so "E/Z wrong" for
RDKit means the two RDKit steps disagree.

## What this change fixes

The Rust `compute_layout` path drew 3 of 571 marked molecules with all hydrogens
explicit with the wrong or no definite E/Z: a hydrogen lay on the bond line or
on the other substituent's side, or the chain ran straight through the double
bond. All 571 are now read back as declared, and
`explicit_hydrogen_alkene_ends_keep_the_declared_geometry` tests it. The Python
drawing path already corrected these, so its E/Z numbers do not change; on the
explicit-hydrogen set it loses one clean drawing (377 to 376) with three more
atom clashes. The other sets are identical before and after.

## Known limits

- Bridged and spiro systems stay the weakest class for every engine. Of the
  413, eight are clean under RDKit but not chematic (all by ring angles:
  salen metal complexes, spiro xanthenes, a few cages and macrocycles). They are
  left as they are.
- On explicit-hydrogen input CoordGen is clearly cleaner than chematic.
