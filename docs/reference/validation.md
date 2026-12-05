# Validation report

## v1.2.2 published release

The release tag points to `d7962f9501da9ad2f2cdc5eaddf6d665d79d60bc`.
The [channel verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.2.json)
records the GitHub Release, 20 crates, npm tarball, 25 PyPI wheels plus one
sdist, docs.rs and project site.

All 26 PyPI hashes match the original build. The
[published-wheel recovery run](https://github.com/kent-tokyo/chematic/actions/runs/44887442455)
passed three runtime and eleven chemistry jobs, with chemistry comparisons
on Linux, Windows, macOS arm64 and macOS x86-64. The gate records a
native-parsed bridgehead amine CIP difference against RDKit 2026.03.6 in the
10,000-row lane.

The [published Python benchmark](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-21-v122-published-comparison.md)
uses exact wheels on one macOS arm64 host. It reports descriptor, fingerprint
and bounded MCS results with their output checks.

## v1.2.3 published release

The tag points to `f63733dec7ae8a63262e9ec0c29cd916b2e7954b`.
The [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/45008595311)
completed successfully on its second attempt after PyPI index propagation.
It verified the hashes of 25 wheels and one source distribution, three runtime
lanes and chemistry comparisons on Linux, Windows and both macOS architectures.
The GitHub Release, npm and 20 crates were also published. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.3.json)
was re-checked against the registries on 2026-11-29 (see below).

## v1.2.4 published release

The tag points to `c66a7294aeb82f20c30a9365884e8e16a40bb01a`. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/45158039310)
passed on its second attempt after PyPI index propagation. It verified build
hashes for 25 wheels and one source distribution, runtime checks, and chemistry
comparisons on Linux, Windows and both macOS architectures. The GitHub Release,
npm package and 20 crates were published. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.4.json)
was re-checked against the registries on 2026-11-29 (see below).

The [checked ensemble guide](checked-conformer-ensembles.md) describes the
opt-in Python methods. The [holdout protocol](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-22-platinum-holdout-protocol.md)
and [macrocycle evaluation](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-22-macrocycle-pdb-evaluation.md)
report source-wheel measurements for the identified candidate artifacts;
they do not establish those results for the published wheel.

## v1.2.5 published release

The tag points to `b8c3c56fc83a580e7b18b4d4391c3f6b719ae46b`. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/45724794309)
passed on its second attempt. It ran CI, coverage, package smoke tests,
published-wheel chemistry gates and the npm and crates.io publication jobs.
The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.5.json)
was re-checked against the registries on 2026-11-29 (see below).

The release includes reaction SVG placement and 3D geometry fixes. Their
regression tests cover selected examples; broader 3D quality measurements
remain to be done.

## v1.2.6 published release

The tag points to `fed15fbbc151f2a88f0acdc9ea9d23a200fa6dbd`. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/46156664987)
passed on its second attempt after PyPI index propagation, including the
published-wheel runtime and chemistry jobs. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.6.json)
lists the verified channels.

## v1.2.7 published release

The tag points to `ce0bdcd10ac4bc7baf538e21833e029259312ec6`. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/46221015864)
passed on its second attempt, including the published-wheel runtime and
chemistry jobs. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.7.json)
lists the verified channels.

## v1.2.8 published release

The tag points to `4818e432f098448e438e4d339ca1ec793ceda67b`. crates.io, npm,
PyPI, docs.rs and the project site serve 1.2.8, and every registry file
matches its published digest and the tag commit. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.8.json)
lists the verified channels. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/46260770291)
passed on its first attempt, including the published-wheel runtime and
chemistry jobs. The
[v1.2.8 published-wheel comparison](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-29-v128-published-comparison.md)
measures the published wheel against 1.2.6, 1.2.7, RDKit and COSMolKit.

## v1.2.9 published release

The tag points to `4987cefe866ff56e2f978ee0b88f920918bdffd7`. crates.io, npm
and PyPI serve 1.2.9, and every registry file matches its published digest and
the tag commit; the GitHub Release metadata asset names the same commit. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.9.json)
lists these channels as verified. docs.rs and the project site were not
checked from the cloud host. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/46316589482)
succeeded. 1.2.9 carries the fix for
[GHSA-54g7-x72h-p42v](https://github.com/kent-tokyo/chematic/security/advisories/GHSA-54g7-x72h-p42v).

## v1.2.10 published release

The tag points to `2aebe95f3a694f5d21b3501d54fa273e5d385586`. crates.io, npm
and PyPI serve 1.2.10, and every registry file matches its published digest and
the tag commit; the GitHub Release metadata asset names the same commit. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.10.json)
lists these channels as verified. docs.rs and the project site were not
checked from the cloud host. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/46403902857)
succeeded after one re-run of four Windows post-publish verify jobs, which
had failed because the PyPI index did not yet list 1.2.10.

The release adds RDKit-compatible force-field restraints and fixed points,
`pruneRmsThresh` conformer pruning, core-constrained embedding (`coordMap`,
`ConstrainedEmbed`), `SmartsSet` for matching many SMARTS against streamed
molecules, `SaltRemover`, Böttcher complexity and relevant-cycle counting. It
fixes CDXML stereo round-trips, 2D drawings of cages, bridged and stretched
ring systems, and makes chiral substructure matching compute stereo lazily.

## v1.2.11 published release

The tag points to `79d5efed7d2b795ce263319da02038315aaf5ac0`. crates.io, npm
and PyPI serve 1.2.11, and every registry file matches its published digest and
the tag commit; the GitHub Release metadata asset names the same commit. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.11.json)
lists these channels as verified. docs.rs and the project site were not
checked from the cloud host. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/46573382598)
succeeded after re-runs: Linux wheel jobs failed intermittently downloading
maturin and were re-run one at a time, the PyPI upload was re-run once after a
PyPI-side attestation error, and one macOS post-publish verify job was re-run
after PyPI index lag.

The release adds an MDL RXN V3000 reader and writer that keep stereo, and
reads and writes more Open Babel formats: FASTA, Chem3D Cartesian, Biosym
CAR, CSSR, Alchemy and PubChem compound JSON, plus outputs of fchk, XSF,
SHELX, pw.x, CASTEP, GAMESS, Q-Chem, NWChem, Jaguar, Molpro and ADF.
Annotated MOL/SD/CDXML I/O was checked on third-party files: it now reads
the CTfile spellings RDKit reads and keeps query atoms. Tautomer enumeration
follows RDKit's enamine-to-imine rules. Stereo perception, chiral matching,
RDKit-compatible BFGS, MACCS, QED, Crippen LogP/MR and rotatable bonds are
faster with bit-identical output.

## v1.2.12 published release

The tag points to `881cec5b2e238f8f83e791a15ff671c80ee859a9`. crates.io, npm
and PyPI serve 1.2.12, and every registry file matches its published digest and
the tag commit; the GitHub Release metadata asset names the same commit. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.12.json)
lists these channels as verified. docs.rs and the project site were not
checked from the cloud host. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/46992622931)
succeeded after re-runs: the macOS x86_64 Python 3.9 wheel job got no hosted
runner and was re-run, and one Linux post-publish verify job was re-run after
PyPI index lag.

The release restores full structures from InChI in the pure-Rust reader
(bond orders, charges, mobile hydrogens, protons, isotopes and stereo; 9,983
of 9,990 ChEMBL and NCI InChIs are written back unchanged), adds more Open
Babel formats, PubChem XML, CML Reaction, FPS fingerprint files, mmCIF
assembly and secondary-structure workflows and Butina clustering on
precomputed distances. MCS ring constraints are kept in returned SMARTS,
annotated MOL/SDF writes report what they cannot carry, and several
fingerprints and descriptors are faster with identical output.

## v1.2.13 published release

The tag points to `9d9513e9ac100c720c4d55c25b59a3dd13069961`. crates.io, npm
and PyPI serve 1.2.13, and every registry file matches its published digest and
the tag commit; the GitHub Release metadata asset names the same commit. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.13.json)
lists these channels as verified. docs.rs and the project site were not
checked from the cloud host. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/47283738510)
succeeded after re-runs: Python qualification tests were re-run after a pip
download error, the npm publish was re-run after the publish token was
renewed, and one Linux post-publish verify job was re-run after PyPI index lag.

The release adds an any-to-any format conversion hub with Open Babel format
IDs and bond perception from coordinates, BigSMILES for linear polymers,
`ReactionTemplateSet` for applying many reaction templates to many molecules
(RDKit `IsMoleculeReactant` parity on 51,562 USPTO templates), RDKit's full
2D descriptor list, RDKit FMCS order and isotope comparisons, RDKit's C++ SA
score and other RDKit next-release extensions. Pharmacophore fingerprints
move to format version 2 (`version=1` reproduces 1.2.12), the accurate CIP
engine becomes the Python default, and InChI writing matches RDKit on
deuterium and tritium stereo. Bit vectors, mmCIF contacts, topology and 3D
descriptors, graph matrices, diversity selection and supplier random access
are faster with identical output.

## Channel re-check of v1.2.1 and v1.2.3 to v1.2.7

The channel records for these releases had kept their pre-publication
state. On 2026-11-29 they were replaced with registry observations made by
[`verify_published_channels.py`](https://github.com/kent-tokyo/chematic/blob/main/scripts/release/verify_published_channels.py),
with one `release-artifacts-v<version>-verification-2026-11-29.json` report
per release. For each release, all 20 crates match the crates.io index
checksum and name the tag commit in `.cargo_vcs_info.json`. The npm
`gitHead` and integrity match. The 25 wheels and the sdist match their PyPI
digests. The release metadata asset names the tag commit, and docs.rs serves
the version-pinned page. The site record cites the Pages run that deployed
each tag commit. Only v1.2.7 was the live site version at check time. PyPI
digests are compared with PyPI's own records, not with the original build
artifacts as was done for v1.2.2.

## Retained package and source evidence

| Area | Record |
|---|---|
| Published chemistry | [v1.2.0 runtime](https://github.com/kent-tokyo/chematic/actions/runs/39511354658) and [chemistry](https://github.com/kent-tokyo/chematic/actions/runs/39511354905); [v1.1.3 four-wheel row packet](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-14-v113-published-artifact-packet.md) |
| Published timings | [v1.1.8 Labute ASA](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-19-v118-published-labute-asa-cosmolkit.md), [v1.0.42 Linux and macOS](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-11-v1042-published-rdkit-packet.md), and [v1.0.30 browser Morgan](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-03-v1030-published-linux-three-browser-paired20.md) |
| Reactions and CTfile | [Reaction and workflow fixtures](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-12-rdkit-workflows-expanded-source.md) and [CTfile residuals](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-18-trust-gates-and-residuals.md) |
| 3D | [A6 topology bounds](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-12-a6-rdkit-2026-09-bounds-followup.md) and [torsion search](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-24-etkdg-torsion-search-rdkit.md) |
| Independent evaluation | [v1.1.8 holdout score](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-19-trust-holdout-v1-score.md) and [row data](https://github.com/kent-tokyo/chematic/blob/main/validation/results/2026-10-19-trust-holdout-v1-v118.json) |
| Directory layout | [Validation directory guide](https://github.com/kent-tokyo/chematic/blob/main/validation/README.md): where inputs, expected values and recorded results live |
| Full inventory | [Benchmark index](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/README.md), [historical inventory](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/archive-index.md), and [versioned results](https://github.com/kent-tokyo/chematic/tree/main/validation/results/) |

## How to interpret results

Use the artifact or source revision, comparator, corpus, options, host and
failure policy of each measurement. Refusals and abstentions stay in their
denominators. A speed comparison requires equivalent work and outputs.
Rust CI coverage applies to its declared scope. Chemistry accuracy is
measured by the operation-specific tests. See the
[benchmark method](benchmark.md) and [compatibility scope](compatibility-scope.md).

## Local consistency checks

```bash
python3 scripts/checks/check_release_docs_consistency.py
python3 scripts/checks/check_benchmark_index.py
python3 scripts/checks/check_roadmap_disposition.py
python3 scripts/checks/check_product_names.py
```

See [compatibility scope](compatibility-scope.md), [benchmark method](benchmark.md),
and the [accuracy plan](../plans/rdkit-accuracy-plan.md) for the support boundary.
