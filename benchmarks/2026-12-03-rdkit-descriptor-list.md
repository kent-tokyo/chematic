# RDKit descriptor list against RDKit

On a Linux x86-64 cloud host, CPython 3.13, compare `Mol.rdkit_descriptors()`
from a source build of this branch (version string 1.2.12, unreleased
changes) with RDKit 2026.9.3 `Descriptors.CalcMolDescriptors` on all 10,000
rows of the RDKit.js corpus. Each of the 217 `Descriptors._descList` names is
compared row by row; a value agrees when both are NaN or they are within 1e-6
(relative or absolute). chematic reads either the corpus SMILES (Kekulé and
aromatic spellings as written) or RDKit's canonical SMILES.

| Input to chematic | Rows | Rows with any difference | Names equal on every row |
|---|---:|---:|---:|
| Corpus SMILES | 10,000 | 7 | 210 / 217 |
| RDKit canonical SMILES | 10,000 | 7 | 210 / 217 |

The seven rows are one aminomethyl ferrocene (`FpDensityMorgan1`–`3`, where
chematic's RDKit Morgan port refuses the molecule and returns NaN, and
`BertzCT`) and six bis-quinolinium macrocycles (`NumAliphaticRings`,
`NumAliphaticHeterocycles`, `NumHeterocycles`), whose rings RDKit finds with
its fallback ring finder; the ring count itself agrees.

`BCUT2D_*`, `Ipc` and `AvgIpc` are eigenvalue results. RDKit uses Eigen's
symmetric solver and chematic a Householder/QL solver, so they agree to
rounding rather than bit for bit. `fr_*` patterns with `R1`/`R2` count rings
over the relevant cycles, as RDKit 2026.09 does.

In one single-thread run on the same host, computing all 217 descriptors
for the 10,000 rows took 11.8 s for chematic (a Rust command-line driver,
parsing included) and 31.4 s for RDKit (`CalcMolDescriptors` on parsed
molecules). This is one run, not a paired timing study.

The [comparison script](../scripts/validation/rdkit_descriptor_list_differential.py),
[corpus-SMILES results](../validation/results/rdkit-descriptor-list-2026-12-03-raw.json)
and [canonical-SMILES results](../validation/results/rdkit-descriptor-list-2026-12-03-rdkit-smiles.json)
record the outputs and first differing row per name. This check covers this
corpus and RDKit version; it does not establish agreement on other inputs.
