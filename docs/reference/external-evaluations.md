# Use and evaluation by other projects

Public records that other projects have written about chematic. Each one
describes the version it names; none is an endorsement of later releases, and
none of these projects is affiliated with chematic.

## Use

### Beavyr (3D viewer and editor)

[Beavyr's SMILES builder](https://github.com/peter88szabo/Beavyr/blob/HEAD/docs/smiles-builder.md)
generates 3D structures with `chematic-smiles`, `chematic-chem` and
`chematic-3d` 1.0.33. Its reasons are that it already shares chematic's graph
and CIP model, that failures are reported explicitly, and that stereochemistry
can be checked after minimization. Beavyr states that this is an integration
choice and not a claim of better conformational accuracy.

## Measurements

### Adafede/dioxus (agreement with RDKit)

[Its parity report](https://github.com/Adafede/dioxus/blob/HEAD/docs/benchmarks/parity.md)
tracks agreement between chematic (1.3.9 when read) and RDKit on 914 molecules.
Parsing, Morgan identifiers and mass agreed on all of them. LIPID MAPS class
SMARTS agreed on 784: the difference comes from matching the molecule as
written. Reading it with
[`parse_rdkit_smiles`](rdkit-migration.md) removes hydrogens written as atoms
and perceives aromaticity, and in our rerun of the same molecules and patterns
every one that RDKit can read then agreed.

### mzlab (2D drawing)

[A design study](https://github.com/mzCommons/mzlab/blob/HEAD/docs/agenti/agent-draw.md)
compared 2D layout engines for a new drawing tool, with `chematic-depict`
1.2.1. It measured a high share of clean drawings and short layout times for
chematic, and 57 of 100 declared E/Z double bonds drawn wrong. **The project
did not adopt chematic** and chose to write its own layout.

The E/Z problem it found is no longer present in our
[development measurement](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-24-depiction-geometry/README.md),
which follows the criteria the study described. That is not an independent
rerun.
