# Does the middle double bond stay unspecified?

This independent test follows [John Mayfield’s example on OpenSMILES PR 15](https://github.com/opensmiles/OpenSMILES/pull/15#issuecomment-4382002075). The first row of [the input set](cases.tsv) is his original SMILES. The row johnmay-EZE-both is his proposed failure example. No implementation is assumed to have produced that exact spelling.

## Two short examples

Both tests start with the same E–U–Z input. Each writer gives it exactly the same canonical string as a different control.

| Writer | E–U–Z input | Control | Output for both inputs | State in original order |
|---|---|---|---|---|
| Open Babel | `C/C=C/C=CC(/F)=C/C` | `C/C=C/C=C/C(F)=C/C` (E–E–Z) | `C/C=C/C=C/C(=C/C)/F` | E–E–Z |
| Indigo | `C/C=C/C=CC(/F)=C/C` | `CC=CC=CC(/F)=C/C` (U–U–Z) | `C/C=C(\F)/C=CC=CC` | U–U–Z |

Open Babel specifies the middle bond. Indigo drops the original left-hand configuration. In [John's ring example](https://github.com/opensmiles/OpenSMILES/pull/15#issuecomment-4382002075), both write E–Z–E from E–U–E.

Run either command from the repository root with the corresponding package installed. The [short reproducer](../../../scripts/validation/opensmiles_stereo/trienes/reproduce.py) needs only that one toolkit.

```sh
python scripts/validation/opensmiles_stereo/trienes/reproduce.py openbabel
python scripts/validation/opensmiles_stereo/trienes/reproduce.py indigo
```

See [all identical outputs from different input states](baseline/collisions.tsv).

## Results on 1 January 2027 JST

Read the three letters in the order of the original structure. U means unspecified. We track that order even when a writer reverses the chain or starts at a different atom.

| Writer | Original E/Z/U states retained on the 104 target inputs | New E | New Z | Outer specification lost | Controls retained |
|---|---:|---:|---:|---:|---:|
| chematic 1.4.1 | 104 | 0 | 0 | 0 | 98/98 |
| RDKit 2026.09.3 | 104 | 0 | 0 | 0 | 98/98 |
| Open Babel 3.2.1 | 0 | 52 | 52 | 0 | 98/98 |
| Indigo 1.49.0 | 0 | 48 | 48 | 8 | 98/98 |
| CDK 2.14.1 | 104 | 0 | 0 | 0 | 98/98 |

The 104 target strings represent 40 distinct combinations of skeleton and stereochemical state. For eight skeletons we varied the two outer configurations and the placement of the directional marks (8 × 4 × 3). In two short, singly branched chains only one placement was tested for each outer combination (2 × 4). The 98 controls consist of 80 fully specified inputs, 10 fully unspecified inputs, and eight with only one outer configuration specified. This deliberately challenging set does not estimate error rates in chemical databases.

## Unspecified outer bonds

The 202 inputs above cover 17 of the 27 possible E/Z/U combinations. The other ten have a specified middle bond and at least one unspecified outer bond. They are included as one input each on the `chain` skeleton, with IDs ending in `-middle`. Marks on the two shared single bonds define the middle bond. An outer bond is unspecified because its terminal mark is absent. These inputs can reveal a writer that adds an outer configuration while preserving the middle one.

| Writer | States retained | Outer configurations added |
|---|---:|---:|
| chematic 1.4.1 | 10/10 | 0 |
| RDKit 2026.09.3 | 10/10 | 0 |
| Open Babel 3.2.1 | 10/10 | 0 |
| Indigo 1.49.0 | 10/10 | 0 |
| CDK 2.14.1 | 10/10 | 0 |

One skeleton and one placement were tested for each combination, so this does not cover rings or other ways to place the marks.

## Read checks

The first read agreed with the expected state in all 1,060 observations. The writers received fresh objects. All 5,300 subsequent reads agreed with the state independently decoded from the emitted text. Where the state changed, it therefore changed in the output and was already visible before a second toolkit read it. All output graphs retained element labels, connectivity and bond orders.

## Inspect the data

* [matrix.tsv](baseline/matrix.tsv) compares the state encoded by each writer for each input. [summary.tsv](baseline/summary.tsv) gives aggregate counts. [pairs.tsv](baseline/pairs.tsv) counts complete preservation out of 212 for each writer–reader pair.
* [writers.tsv](baseline/writers.tsv) records the initial read, emitted text and its independently decoded state. [transfers.tsv](baseline/transfers.tsv) records each subsequent read. Join them on id and writer. Version refers to the writer in the first file and the reader in the second.
* [cases.tsv](cases.tsv) uses zero-based atom indices in the input. Each four-atom path runs from the selected high-priority ligand through C=C to the other high-priority ligand. The graph matcher transfers these paths to the output. A non-unique path mapping stops the run. The decoder handles only the input alphabet of these tests. It reconciles ring directions and reverses each sign as needed when substituents change. Only marks on both ends of a double bond define its configuration.
* The baseline uses chematic from_smiles and Mol.smiles, RDKit MolFromSmiles and MolToSmiles with canonical and isomeric flags, Open Babel smi to can, Indigo loadMolecule and canonicalSmiles, and CDK SmilesParser with strict mode off and SmilesGenerator.absolute(). No inference is made about other modes or versions.
* Readers inspect CIP descriptors in chematic, bond stereo in RDKit, OBCisTransStereo in Open Babel, and IDoubleBondStereochemistry in CDK. Indigo uses bondStereo to check presence and reciprocal exactMatch against reference forms in each family to identify the state. These references use the same Indigo reader, so that check alone cannot establish absolute orientation. The separate direction decoder and other four readers provide cross-checks.

## Run the full comparison

See the [setup and commands](../README.md#reproduce). The comparisons track stereochemical states across different traversals of the same graph.
