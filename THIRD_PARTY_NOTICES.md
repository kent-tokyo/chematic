# Third-Party Notices

chematic is dual-licensed under MIT OR Apache-2.0 (see `LICENSE-MIT` /
`LICENSE-APACHE`). This file lists source-code-level derivations from
third-party projects, distinct from the compiled/linked dependency tree
covered by ordinary Cargo license metadata.

The project's copyright holder is Kentaro Tanabe (kent-tokyo). See `NOTICE` for the
project attribution notice; the third-party notices below remain separate.

## NITE-CHRIP Japanese regulatory list

`crates/chemilva-regulatory/data/` retains the NITE-CHRIP 化管法 Excel list
retrieved 2026-12-27 and JSON edited by chematic. Source and Excel terms:
https://www.nite.go.jp/chem/prtr/msds/msmate.html . Copying, commercial use
and adaptation are permitted with attribution and disclosure of edits.
The data are not created or endorsed by NITE, and are supplied without
accuracy or liability guarantees. The source data terms are separate from
the code license. Transformation details and source hash are in the
[crate README](crates/chematic-regulatory/README.md) and each lookup result.
CAS RN is a registered trademark of the American Chemical Society.

## Japan Customs tariff tables

`crates/chemilva-hs/data/` holds code and description columns extracted from
the Japan Customs import tariff (2026-12-03, Japanese and English) and export
statistical schedule (2026-01-01), chapters 28, 29 and 38, retrieved
2026-12-28 and reformatted by chematic. Reused under the Public Data License 1.0:
https://www.customs.go.jp/kyotsu/rules.htm . 出典：税関ホームページ
(https://www.customs.go.jp/) を加工して作成. Not created or endorsed by Japan
Customs. Page URLs and SHA-256 hashes are in each file.

## MHLW and e-Gov regulatory sources

`crates/chemilva-regulatory/data/registry/` archives the MHLW ISHL workbook
updated 2026-06-05 and e-Gov JSON legal-text editions of the CSCL Enforcement
Order, Poisonous and Deleterious Substances Control Act and Designation Order.
Retrieved 2026-12-27, processed by chematic, not endorsed by the publishers.
Original file hashes, source/terms URLs and transformation disclosures are
included in the derived snapshots. Sources are attributed to the Ministry of
Health, Labour and Welfare and the Digital Agency/e-Gov. Their public content
reuse terms are separate from this repository's code license:
https://www.mhlw.go.jp/chosakuken/index.html and https://laws.e-gov.go.jp/terms .
Legal definitions and conditions are retained; no CAS mappings are inferred
from e-Gov statutory text. Details: `crates/chematic-regulatory/README.md`.

## NITE GHS import tooling

`chematic-ghs` includes independently written acquisition and local import
code, without NITE GHS source files or a transformed database. Callers must
review the [GHS terms](https://www.chem-info.nite.go.jp/chem/ghs/ghs_nite_download.html)
and [general NITE policy](https://www.nite.go.jp/homepage/policy.html) for their
use, including any permission needed for redistribution. The code license
conveys no rights in acquired data. Local outputs preserve source attribution,
terms, hashes and processing disclosure; NITE does not endorse the output.

## scikit-image classic marching-cubes table

`crates/chematic-surface/src/classic_table.rs` is decoded from the
`CASESCLASSIC` lookup table in scikit-image v0.25.2,
`skimage/measure/_marching_cubes_lewiner_luts.py`.
Copyright 2009–2022 the scikit-image team, BSD-3-Clause. The full upstream
license is retained at `crates/chematic-surface/SCIKIT-IMAGE-LICENSE`.
Source: https://github.com/scikit-image/scikit-image/blob/v0.25.2/skimage/measure/_marching_cubes_lewiner_luts.py

## RDKit aromaticity implementation

`crates/chematic-perception/src/rdkit_parity.rs` is a source-verified,
line-level port of specific functions from RDKit's default aromaticity
model implementation, built as a diagnostic reference engine.

Derived from:

```
File:            Code/GraphMol/Aromaticity.cpp
Functions:       getAtomDonorTypeArom, countAtomElec, isAtomCandForArom,
                  applyHuckel, applyHuckelToFused
RDKit commit:    e89c9f656a694fab4105139844cba88d2e013354, an ancestor of
                 release tag Release_2026_03_4 (which resolves to
                 8afba32ec539dcb2369bc84549d802aca3f7eb39). This file is
                 byte-identical between the two commits (independently
                 diffed during Morgan M4-A0's provenance audit), so the
                 cited functions are unaffected by which commit is used.
Source URL:      https://github.com/rdkit/rdkit/blob/e89c9f656a694fab4105139844cba88d2e013354/Code/GraphMol/Aromaticity.cpp
```

```
Copyright (C) 2003-2022 Greg Landrum and other RDKit contributors
```

Licensed under the BSD 3-Clause License. Full license text below, reproduced
from RDKit's `license.txt` at the commit above.

## RDKit Morgan fingerprint hashing implementation

`crates/chematic-fp/src/rdkit_morgan_hash.rs` is a source-verified, line-level
port of RDKit's Morgan fingerprint hash-combine machinery (connectivity
invariant, bond invariant, per-round environment hash), originally built as a
diagnostic-only reference engine for Milestone M4-A0. Its core (`expand_one_pass`,
`checked_bond_invariant`) is now also reused by the production, fallible
`rdkit_morgan_ecfp4_experimental` API in `crates/chematic-fp/src/rdkit_morgan_ecfp4.rs`
(see `validation/README.md`'s Phase B section) — the diagnostic module itself
remains diagnostics-feature-gated; only the promoted internals are linked into
production.

Derived from:

```
File:            Code/GraphMol/Fingerprints/MorganGenerator.cpp
                 Code/GraphMol/Fingerprints/FingerprintUtil.cpp
                 Code/RDGeneral/hash/hash.hpp
                 Code/GraphMol/Bond.h
Functions:       MorganEnvGenerator<OutputType>::getEnvironments,
                 MorganAtomInvGenerator::getConnectivityInvariants,
                 MorganBondInvGenerator::getBondInvariants,
                 gboost::hash_combine, hash_value(std::pair), hash_range,
                 Bond::BondType enum ordinal values
RDKit release:   Release_2026_03_4
RDKit commit:    8afba32ec539dcb2369bc84549d802aca3f7eb39
Source URL:      https://github.com/rdkit/rdkit/blob/8afba32ec539dcb2369bc84549d802aca3f7eb39/Code/GraphMol/Fingerprints/MorganGenerator.cpp
```

This commit was independently resolved via the GitHub tags API
(`GET /repos/rdkit/rdkit/git/refs/tags/Release_2026_03_4`), not reused from
the aromaticity port's citation above — that citation
(`e89c9f656a694fab4105139844cba88d2e013354`) turned out to be an ancestor
commit, not the tag's actual resolution (see that section's corrected
wording above; the cited file is byte-identical between the two commits,
so no functional correction was needed there).

`crates/chematic-fp/src/morgan_environment.rs`'s own doc comment (PR #123,
predating this audit) separately cites commit
`0062b670640352ab63d6256be608615e87e1af53` for
`Code/GraphMol/Fingerprints/MorganGenerator.cpp`'s
`MorganEnvGenerator<OutputType>::getEnvironments` — independently diffed
during this audit: that commit is **not** an ancestor of the
`Release_2026_03_4` tag (diverged history, `ahead_by: 78, behind_by: 95`
from the tag resolution). The file as a whole differs by one unrelated
line (a parameter type change in a *different* function,
`updateAdditionalOutput`'s `bitId` parameter, `uint64_t`→`size_t`); the
specifically-cited `getEnvironments` function itself is byte-identical
between the two commits, so `morgan_environment.rs`'s algorithm was
unaffected — its doc comment has been updated in place with this finding
rather than left stale.

```
Copyright (C) 2003-2022 Greg Landrum and other RDKit contributors
```

Licensed under the BSD 3-Clause License (same text as above).

### Additional RDKit-derived compatibility code

The following source files also implement compatibility behavior or copied
constant/pattern data from RDKit and are covered by the same BSD-3-Clause
notice above. They must retain this notice in source and binary distributions:

`crates/chematic-3d/src/rdkit_embed/molecule/aio_acceptance.rs` and
`crates/chematic-3d/src/rdkit_embed/etk/k_checks.rs` follow the acceptance
checks in RDKit's `Code/GraphMol/DistGeomHelpers/Embedder.cpp` from
`Release_2026_09_3`, copyright (C) 2004–2026 Greg Landrum and other RDKit
contributors, under the same BSD 3-Clause License.

`crates/chematic-3d/src/rdkit_embed/linear_angle.rs` uses the existing angle
constraint arithmetic based on RDKit's `Code/ForceField/AngleConstraints.cpp`
from `Release_2026_09_3`, copyright (C) 2024–2026 Niels Maeder and other
RDKit contributors, under the same BSD 3-Clause License.

`crates/chematic-3d/src/rdkit_embed/harmonic_distance.rs` follows the
flat-bottom restraint in RDKit
[`DistanceConstraints.cpp`](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/ForceField/DistanceConstraints.cpp)
from `Release_2026_09_3`, copyright (C) 2024–2026 Niels Maeder and other
RDKit contributors, under the same BSD 3-Clause License. Its all-dimensions
gradient mode additionally differentiates the fourth coordinate.

`crates/chematic-3d/src/rdkit_embed/aio_base_field.rs` and its base-field
construction follow RDKit's `Code/DistGeom/DistGeomUtils.cpp`, copyright
(C) 2004–2026 Greg Landrum and other RDKit contributors, and force constants
from `Code/GraphMol/ForceFieldHelpers/CrystalFF/TorsionPreferences.h`, copyright
(C) 2017–2026 Sereina Riniker and other RDKit contributors, from
`Release_2026_09_3`, under the same BSD 3-Clause License.

`crates/chematic-3d/src/rdkit_embed/planarity.rs` follows RDKit's
[`PlanarityContribs.cpp`](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/GraphMol/ForceFieldHelpers/CrystalFF/PlanarityContribs.cpp)
from `Release_2026_09_3`, copyright (C) 2026 Niels Maeder and other RDKit
contributors, under the same BSD 3-Clause License.

`crates/chematic-3d/src/rdkit_embed/planarity_field.rs` follows the
planarity-term ordering and Gaussian all-in-one force constant in
[`DistGeomUtils.cpp`](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/DistGeom/DistGeomUtils.cpp)
and [`TorsionPreferences.h`](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/GraphMol/ForceFieldHelpers/CrystalFF/TorsionPreferences.h)
from the same release, copyright (C) 2004–2026 Greg Landrum and other RDKit
contributors, and copyright (C) 2017–2026 Sereina Riniker and other RDKit
contributors, respectively, under the same BSD 3-Clause License.

The v1.0.40-v1.0.41 compatibility work was checked against RDKit tag
`Release_2026_03_1` (commit
`351f8f378f8ad6bbd517980c38896e66bf907af8`):
https://github.com/rdkit/rdkit/tree/Release_2026_03_1

```
crates/chematic-fp/src/rdkit_pattern.rs
crates/chematic-fp/src/rdkit_rdk.rs
crates/chematic-fp/src/rdkit_layered.rs
crates/chematic-fp/src/rdkit_torsion.rs
crates/chematic-fp/src/rdkit_atom_pair.rs
crates/chematic-fp/src/rdkit_isotope_delta_table.rs
crates/chematic-chem/src/gasteiger.rs
crates/chematic-perception/src/rdkit_parity.rs
crates/chematic-perception/src/rdkit_canon.rs
crates/chematic-perception/src/rdkit_sssr_order.rs
crates/chematic-perception/src/rdkit_model_hook.rs
crates/chematic-chem/src/descriptors.rs
crates/chematic-chem/src/topo_descriptors.rs
crates/chematic-chem/src/vsa.rs
crates/chematic-cip/src/compare.rs
crates/chematic-rxn/src/rdkit_stereo.rs
crates/chematic-rxn/src/transform.rs
crates/chematic-smarts/src/match_vf2.rs
crates/chematic-smiles/src/rdkit/molblock.rs
crates/chematic-smiles/src/rdkit/
crates/chematic-smarts/src/rdkit_parity_match.rs
crates/chematic-3d/src/rdkit_embed/
crates/chematic-ff/src/rdkit_uff.rs
crates/chematic-fp/src/rdkit_avalon/convert.rs
```

These are compatibility implementations, not a copy or redistribution of
the RDKit build. This inventory is a copyright/license notice; it is not a
patent or freedom-to-operate opinion. No patent clearance is claimed for any
algorithm merely because its reference implementation is BSD-licensed.

### RDKit ordered path enumeration extension

`crates/chematic-smiles/src/rdkit/path_enumeration.rs` and its `search.rs`
follow `findAllPathsOfLengthsMtoN`, `findAllPathsOfLengthN`,
`pathFinderHelper` and `extendPaths` in RDKit `Release_2026_09_1`,
`Code/GraphMol/Subgraphs/Subgraphs.cpp` (commit
`fece8caa860bdf6c9c82bdb9253f22a0cf87150c`), under the BSD-3-Clause notice
above. Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors.
The port retains ordered expansion, final ring closures, bond-set deduplication
and shortest-mode hydrogen behavior. Unweighted BFS for distances, fallible
storage, work/output limits and early impossible-length termination are
chematic implementation choices.

### RDKit atom environment extension

`crates/chematic-smiles/src/rdkit/atom_environment.rs` follows
`findAtomEnvironmentOfRadiusN` in RDKit `Release_2026_09_1`,
`Code/GraphMol/Subgraphs/Subgraphs.cpp` (commit
`fece8caa860bdf6c9c82bdb9253f22a0cf87150c`), under the BSD-3-Clause notice
above. Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors.
The ordered pending-bond semantics are retained; bounded fallible frontiers
and independent output maps are chematic API choices.

### RDKit graph query extensions

`crates/chematic-smiles/src/rdkit/graph_queries.rs` follows adjacency valence
contributions and shortest-path neighbor ordering from RDKit
`Release_2026_09_1`, `Code/GraphMol/Matrices.cpp`, under the BSD-3-Clause
notice above. Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors.
Upstream Matrices.cpp copyright (C) 2003-2008 Greg Landrum and Rational Discovery LLC.
The implementation reuses the existing sanitized model and checked matrix
storage. Input caps, fallible allocation and refusing nonzero `emptyVal`
are chematic API choices.

### Configurable Layered fingerprint extensions

The shared hashing and checked parameter/path-enumeration extensions in
`crates/chematic-fp/src/rdkit_layered/` derive behavioral details from RDKit
`Release_2026_09_1`, `Code/GraphMol/Fingerprints/Fingerprints.cpp` and
`Code/GraphMol/Subgraphs/Subgraphs.cpp`. They retain the BSD-3-Clause notice
above. Copyright (C) 2003-2026 Greg Landrum and other RDKit contributors.
The Rust default hashing implementation was refactored without changing its
existing fixed-profile contract. Bounded computation, checked unsupported
branches and immutable counter results are chematic API choices.

## RDKit SA score fragment table

`crates/chematic-chem/data/rdkit_sascore_fragments.bin` (built in with the
`rdkit-sa-score-table` feature, on in the Python package) is converted from
RDKit's `Contrib/SA_Score/fpscores.pkl.gz` by
`scripts/generators/build_rdkit_sascore_table.py`.
Copyright (c) 2013, Novartis Institutes for BioMedical Research Inc.
All rights reserved. It is distributed under the BSD 3-Clause License, with the
[conditions and disclaimer](#bsd-3-clause-license) reproduced below; the name of
Novartis Institutes for BioMedical Research Inc. may not be used to endorse or
promote derived products without specific prior written permission.

## Avalon Cheminformatics Toolkit (Avalon fingerprint)

`crates/chematic-fp/src/rdkit_avalon/` (`mod.rs`, `rings.rs`,
`fingerprint.rs`, `molfile.rs`) is a line-level port of the fingerprint code
of the Avalon Cheminformatics Toolkit, the C library RDKit's
`rdkit.Avalon.pyAvalonTools.GetAvalonFP` calls. The version is the one RDKit
2026.03 downloads (`External/AvalonTools/CMakeLists.txt`).

Derived from:

```
Project:         Avalon Cheminformatics Toolkit (rdkit/ava-formake)
Version:         tag AvalonToolkit_2.0.5-pre.3
                 (commit cdcfc251b4a2e4cc4cc0e450c9114ef953626f35)
Source URL:      https://github.com/rdkit/ava-formake/tree/AvalonToolkit_2.0.5-pre.3
Files:           src/main/C/common/ssmatch.c (CountFingerprintPatterns,
                   SetPathBitsRec, SetPathLengthFlags, SpecialNeighboursRec,
                   SetFeatureBits, SetFingerprintBits)
                 src/main/C/common/perceive.c (SetRingSizeFlags,
                   PerceiveAromaticBonds, PerceiveDYAromaticity)
                 src/main/C/common/graph.c (RingList, SortRings, CombineRings,
                   ProperRingPairs)
                 src/main/C/common/set.c (bit sets)
                 src/main/C/common/utilities.c (RingState, SetupNeighbourhood,
                   ImplicitHydrogens, ComputeImplicitH, periodic_table)
                 src/main/C/common/hashcode.c (next_hash, hash_position,
                   hash_string)
                 src/main/C/common/reaccsio.c (MolStr2Mol field semantics)
License:         BSD-3-Clause
Copyright:       Copyright 2001-2011 Novartis Pharma AG. All rights reserved.
                 hashcode.c: Copyright (c) 2010, Novartis Institutes for
                 BioMedical Research Inc. All rights reserved.
```

The toolkit's `license.txt` (BSD-3-Clause):

```
Copyright 2001-2011 Novartis Pharma AG. All rights reserved.

Redistribution and use in source and binary forms, with or without modification, are
permitted provided that the following conditions are met:

   1. Redistributions of source code must retain the above copyright notice, this list of
      conditions and the following disclaimer.

   2. Redistributions in binary form must reproduce the above copyright notice, this list
      of conditions and the following disclaimer in the documentation and/or other materials
      provided with the distribution.

   3. Neither the name of Novartis Institutes for BioMedical Research Inc.
      nor the names of its contributors may be used to endorse or promote
      products derived from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY NOVARTIS PHARMA AG ''AS IS'' AND ANY EXPRESS OR IMPLIED
WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND
FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL <COPYRIGHT HOLDER> OR
CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF
ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

The views and conclusions contained in the software and documentation are those of the
authors and should not be interpreted as representing official policies, either expressed
or implied, of Novartis Pharma AG.
```

The way RDKit feeds the toolkit (`External/AvalonTools/AvalonTools.cpp`:
`getAvalonFP`, `getFp`, `molToReaccs`) and writes the MOL block it reads
(`Code/GraphMol/FileParsers/MolFileWriter.cpp`, `Code/GraphMol/Kekulize.cpp`,
RDKit tag `Release_2026_03_1`) is followed in
`crates/chematic-fp/src/rdkit_avalon/convert.rs` and
`crates/chematic-smiles/src/rdkit/molblock.rs`, covered by the RDKit
BSD-3-Clause notice above.

## CoordGen adamantane drawing (2026-11-29)

`ADAMANTANE_BRIDGEHEADS` and `ADAMANTANE_LINKS` in
`crates/chematic-depict/src/layout/rings.rs` are the 2D coordinates that
CoordGen (Schrödinger's CoordgenLibs, called through RDKit 2026.09.2 with
`rdDepictor.SetPreferCoordGen(True)`) gives adamantane, scaled to one bond
length, then moved by at most 0.23 bond lengths per atom so that the
bridgeheads stay at least 0.9 bond lengths apart. CoordgenLibs is distributed under the BSD 3-Clause License:

```
Copyright (c) 2017, Schrödinger, Inc.
```

The [BSD 3-Clause conditions and disclaimer](#bsd-3-clause-license) apply.
The crate archive includes the [CoordgenLibs notice](crates/chematic-depict/THIRD_PARTY_NOTICES.md).

## IUPAC InChI source

The optional `native-inchi` feature vendors the IUPAC InChI source under
`crates/chematic-inchi/vendor/inchi-src`. That source is distributed under
its own MIT license and retains its upstream headers. The vendored tree also
contains component notices (including the `stb_sprintf` and SHA-2 notices);
they remain applicable and are not relicensed as chematic code. This optional
feature is therefore excluded from the claim that the default build is
FFI-free.

## Research and patent boundary

Research-derived descriptors or fingerprints with unresolved FTO review are
not part of the public v1.0 surface. In particular, Spectrophores and the
rejected geometry-aware spectral fingerprint are not shipped. Existing
MMFF94, ETKDG, and other published-method implementations use cited sources;
any source-derived portions are identified in the notices below; this repository makes no patent-clearance
claim for them.

### BSD 3-Clause License

```
BSD 3-Clause License

Copyright (c) 2006-2015, Rational Discovery LLC, Greg Landrum, and Julie Penzotti and others
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## Chemistry speed comparison inputs (2026-10-14)

The fixed input slices and their structural outputs retain the terms of the
existing common corpus. ChEMBL-derived records are attributed to the ChEMBL
team at EMBL-EBI and remain under CC BY-SA 3.0:
https://chembl.gitbook.io/chembl-interface-documentation/about#data-licensing

NCI examples originate from RDKit's distributed `Data/NCI/first_5K.smi`:
https://github.com/rdkit/rdkit/blob/master/Data/NCI/first_5K.smi
The RDKit BSD-3-Clause notice reproduced above is retained. The synthetic
linear-chain profile is original project input under MIT OR Apache-2.0.

Exact paths, source rows, transformations, oracle settings, expected results,
and normalized payload hashes are recorded in
`validation/benchmark_corpora/chemistry-speed-followups-v1.manifest.json`.
These data notices do not change the license of project implementation code.

## HIN aromatic-bond fixture (2026-10-15)

`validation/openbabel_issues/hin/aromatic-ring.hin` is original synthetic
project input under MIT OR Apache-2.0. No Open Babel source code or issue
attachment was copied. The issue and format documentation are referenced
for the behavior and file syntax; the fixture manifest records provenance,
expected MDL bond semantics and a SHA-256 digest.

## wwPDB Chemical Component Dictionary validation data (2026-10-16)

The parsed CCD records in
`validation/results/openbabel-ccd-2026-10-16.json` derive from the official
RCSB downloads of GLY, HOH, ALA, NA, CL, BEN, ATP and HEM. Their download URLs
and exact input hashes are recorded there. Attribution: wwPDB / RCSB PDB
Chemical Component Dictionary, https://www.wwpdb.org/data/ccd.

PDB archive data are available under the CC0 1.0 Universal public-domain
dedication: https://www.wwpdb.org/about/usage-policies.
The original synthetic water fixture has separate MIT OR Apache-2.0 provenance
in `validation/openbabel_issues/ccd/manifest.json`. No Open Babel or Gemmi
implementation is included in this feature; Gemmi 0.7.5 is used only as an
external validation oracle.


## Explicit-charge Coulomb reference conventions (2026-10-17)

`crates/chematic-py/python/chematic/_coulomb_field.py` independently implements
the standard vacuum Coulomb equation. Its legacy conversion constant and
scalar-call conventions reference RDKit
`Release_2026_09_1/Code/GraphMol/MolInteractionFields/MIFDescriptors.cpp`:
https://github.com/rdkit/rdkit/blob/Release_2026_09_1/Code/GraphMol/MolInteractionFields/MIFDescriptors.cpp

The reference file is copyright (c) 2014-2024, Novartis Institutes for
BioMedical Research and other RDKit contributors, under the BSD 3-Clause
license reproduced above. No C++ implementation or issue attachment is
bundled. The comparison fixtures are original synthetic project inputs under
MIT OR Apache-2.0; the RDKit wheel is an external validation oracle.


The follow-up `_coulomb_dielectric.py` independently implements the same
reference's local-solvation equation and empirical neighbor-depth convention.
The Novartis/RDKit copyright and BSD 3-Clause notice above also apply to
that reference. No C++ source is bundled. The new comparison inputs remain
original synthetic project data under MIT OR Apache-2.0.

## XBS output format references (2026-10-17)

`crates/chematic-py/python/chematic/_xbs.py` is independently implemented
from the XBS author-supplied manual distributed by Debian:
https://manpages.debian.org/bookworm/xbs/xbs.1.en.html
No XBS or Open Babel implementation or manual example fixture is included.
The fixture in `validation/openbabel_issues/xbs/` and the seeded validation
inputs are original project data under MIT OR Apache-2.0. External hofmann
0.21.1 is used solely as a parser oracle, not bundled as a dependency.

## XYZ atom-data format references (2026-10-17)

`crates/chematic-py/python/chematic/_xyz_atom_data.py` is an independent
implementation of the headerless layout requested in Open Babel issue #1703
and of the ASE-documented named extxyz property syntax. No Open Babel/ASE
source or issue example coordinates are copied. The fixtures under
`validation/openbabel_issues/xyz_atom_data/` and seeded validation inputs
are original project data under MIT OR Apache-2.0. ASE 3.26.0 is an external
validation oracle, not a runtime dependency or vendored implementation.

## XSF geometry format references (2026-10-17)

`crates/chematic-py/python/chematic/_xsf.py` independently implements the
static geometry syntax in the XCrySDen distribution's XSF specification:
https://web.mit.edu/xcrysden_v1.5.60/www/XCRYSDEN/doc/XSF.html
No external implementation or manual example coordinates are copied. The
CIF in `validation/openbabel_issues/xsf/` and seeded structure inputs are
original project data under MIT OR Apache-2.0. ASE 3.26.0 and Open Babel
3.2.1 are external reader oracles, not bundled implementations.

## RDKit Gaussian torsion profiles (2026.09.3)

`crates/chematic-3d/src/rdkit_embed/gaussian_torsion.rs` follows the scalar
energy, angular derivative, grid, interpolation and Cartesian gradient in RDKit's
`Code/GraphMol/ForceFieldHelpers/CrystalFF/GaussianTorsionAngleContribs.cpp`,
`GaussianTorsionAngleContribs.h`, and `TorsionPreferences.cpp`. The associated
reference fixtures contain Gaussian coefficients from RDKit's
`gaussTorsionPreferences_v4.h`, `gaussTorsionPreferences_v4_smallrings.h`,
and `gaussTorsionPreferences_v4_macrocycles.h` and numerical values obtained
from the RDKit wheel. The matching tables in
`crates/chematic-3d/src/rdkit_embed/gaussian_torsion_data/` contain SMARTS and
coefficients converted from those same three headers, retaining their ordering.
`gaussian_torsion_field.rs` aggregates those Gaussian terms into molecular
energies and Cartesian gradients using the same reference contribution order.
The Gaussian source and data headers identify Copyright
(C) 2026 ETH Zurich and other RDKit contributors; author Niels Maeder.
`TorsionPreferences.cpp` identifies Copyright (C) 2017-2026 Sereina Riniker
and other RDKit contributors. They are distributed under
the [BSD 3-Clause License](#bsd-3-clause-license), reproduced above. The
reference release is `Release_2026_09_3`, commit
`2b54009e0b381fa12447402412dd0701d16f8138`. The source files are available at
https://github.com/rdkit/rdkit/tree/2b54009e0b381fa12447402412dd0701d16f8138/Code/GraphMol/ForceFieldHelpers/CrystalFF.

This component does not implement ETKDGv4 embedding, and its inclusion is not
a patent-clearance conclusion.

## OPSIN name to structure converter

`crates/chematic-iupac/src/opsin/` is a Rust port of parts of OPSIN 2.10.0
(https://github.com/dan2097/opsin). `lexicon.bin` in that directory is
generated by `tools/opsin_tables/generate.py` from OPSIN's grammar, token
lists and token regular expressions.
Copyright 2017 Daniel Lowe, MIT license. The full license is retained at
`crates/chematic-iupac/OPSIN-LICENSE`.

## e-Gov PRTR/SDS mixture product rules

`crates/chemilva-regulatory/data/mixture/` archives official e-Gov PRTR Act
and enforcement-order JSON plus independently transformed product screening
rules. Source: https://laws.e-gov.go.jp/ . Reuse follows the site's PDL1 terms
at https://laws.e-gov.go.jp/terms . Each rule retains statutory references,
raw conditions, effective dates and source attribution/hashes. The transformed
rules are edited by chematic, not created or endorsed by the Digital Agency;
they do not provide legal-compliance assurance or infer chemical membership.

## International chemical-source adapters

`international_sources` under `scripts/generators/` contains original import
code, without foreign source PDFs, workbooks, ZIPs or converted databases.
Inputs remain caller-local. See `docs/reference/international-regulatory-sources.md`
for official publisher URLs, source rights, edition scope and processing notes.
The code license is not a data license. Source-dependent CAS/EC/KE/accession or
serial identifiers are retained only from caller-provided official artifacts;
no source databases or proprietary chemical identities are reconstructed.
