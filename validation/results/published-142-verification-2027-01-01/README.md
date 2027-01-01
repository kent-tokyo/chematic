# chematic 1.4.2 published artifacts, checked 2027-01-01

Host: Linux x86-64 cloud container, CPython 3.13. RDKit 2026.9.3. Nothing was
built from the repository except the scripts and fixtures.

| Check | Artifact | Result |
| --- | --- | --- |
| Standard InChI from V2000 drawings (drawing path) | crates.io `chematic-mol` and `chematic-inchi` 1.4.2, full native build | 4,188 of 4,188 equal to the InChI library's Molfile conversion ([summary](inchi-summary.json)) |
| 217 descriptors, 10,000 molecules | PyPI wheel | no differing row ([output](descriptor-parity.json)) |
| Substructure and tautomer search | PyPI wheel | 0 mismatches in 30 queries x 3,000 and 93,000 tautomer comparisons ([output](search-parity.txt)) |
| CIP Validation Suite | PyPI wheel | 6,366 of 6,378 correct, 12 lost, 0 flipped, 0 invented ([summary](stereo-summary.md)) |
| `generate_3d`, 9,999 molecules | PyPI wheel | 11 failing molecules, RDKit 57 ([report](structure-3d.json)) |

The InChI check is `validation/inchi_interoperability` with its two path
dependencies replaced by `=1.4.2` from crates.io.

The Release workflow of the tag (run 53065586129) already ran the published
wheel runtime and chemistry gates on Linux, macOS and Windows.

Not checked here: macOS and Windows for the rows above, and the npm package.

## The 11 `generate_3d` failures

Every one of them also fails with RDKit's ETKDG in the same run: seven with the
same problem and four with no coordinates at all.

| Molecules | Problem | RDKit |
| --- | --- | --- |
| 3 fullerene derivatives | bond length | no coordinates |
| 1 nickel complex | bond length, clash | no coordinates |
| 2 zinc dithiocarbamates, 1 zinc oxalate, 1 cadmium complex | clash | clash |
| 1 cerium and 1 thorium complex | bond length | bond length |
| 1 caged amine | chirality | chirality |

Other ETKDG seeds (tried 1, 7, 3 and 11, without the three fullerene
derivatives) give a geometry that passes for the three zinc compounds with some
seeds, and for none of the other five. No default was changed for them.

So 3 of the 11 could pass by changing the seed or retry order, which would
change default coordinates. For the other 8 (3 fullerenes, the nickel, cadmium,
cerium and thorium complexes and the caged amine) no seed or retry tried here
gives a passing geometry, including RDKit with the retry below.

## RDKit with the same kind of retry

The 57 RDKit failures above include 50 molecules for which the default
ETKDGv3 call returned no coordinates. chematic retries such molecules with
random starting coordinates, so those 50 were embedded again with RDKit
2026.9.3 using `useRandomCoords=True`, `maxIterations=3`, `randomSeed=42` and
`timeout=60`, and checked with the same geometry and stereo tests.

- 33 of the 50 give coordinates with no problem found.
- 17 still give none (2 of them raise `Invariant Violation`).

With that retry RDKit has 24 failing molecules (7 as before, 17 without
coordinates) against 11 for chematic 1.4.2. The 11-to-57 figure overstates
the difference. The two retries are similar but not identical algorithms.
