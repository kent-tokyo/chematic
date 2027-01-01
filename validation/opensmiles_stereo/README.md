# SMILES ring closures and double-bond stereochemistry

Two independent comparisons follow [OpenSMILES issue 14](https://github.com/opensmiles/OpenSMILES/issues/14) and [PR 15](https://github.com/opensmiles/OpenSMILES/pull/15). These focused examples exercise specific reader and writer decisions. They do not estimate error rates in a molecular database.

| Question | Inputs | Recorded observations |
|---|---:|---|
| [How do readers interpret direction marks at a ring closure?](rings/README.md) | 96 | [576 reads](rings/baseline/results.tsv) across five toolkits, with CDK in two modes |
| [Does a writer preserve an unspecified double bond between two specified ones, and an unspecified outer bond beside a specified middle one?](trienes/README.md) | 212 | [1,060 outputs](trienes/baseline/writers.tsv) and [5,300 reads](trienes/baseline/transfers.tsv) across all 25 writer and reader pairs |

For a quick check, start with the [two nine-atom examples](trienes/README.md#two-short-examples). In both studies, U means that the configuration is unspecified. The ring study separates the proposed interpretation of two directional marks from the existing rules and records how readers recover from conflicts.

## Reproduce

Run from the repository root with assertions enabled. The snapshot uses CPython 3.12 on Linux x86-64 and OpenJDK 21. The [runners](../../scripts/validation/opensmiles_stereo/) use released packages, including chematic 1.4.1. The results do not test a locally built wheel.

To verify the tables without chemistry toolkits, use the standard library for rings and NetworkX 3.7 for trienes. The checks below leave the recorded data unchanged.

```sh
scripts=scripts/validation/opensmiles_stereo
python3 "$scripts/rings/check.py"
python3 "$scripts/trienes/check.py"
sha256sum -c validation/opensmiles_stereo/SHA256SUMS
```

To collect fresh observations, use a new output folder. Both runners check the CDK jar digest before loading it. JPype requires a Java runtime.

```sh
scripts=scripts/validation/opensmiles_stereo
work=$(mktemp -d)
python3.12 -m venv "$work/venv"
. "$work/venv/bin/activate"
python -m pip install -r "$scripts/requirements.txt"
curl -fL https://github.com/cdk/cdk/releases/download/cdk-2.14.1/cdk-2.14.1.jar -o "$work/cdk.jar"
python "$scripts/rings/check_refs.py"
python "$scripts/rings/run.py" "$work/cdk.jar" --output "$work/rings"
python "$scripts/rings/check.py" "$work/rings"
python "$scripts/trienes/run.py" "$work/cdk.jar" --output "$work/trienes"
python "$scripts/trienes/check.py" "$work/trienes"
```

The last check for each study writes summary tables in the new folder and reports changed states relative to the recorded run. Exit status 1 indicates differences to investigate, which may include improvements. The checks compare molecular states across atom orderings. They allow different output spellings.

## Provenance and scope

The row ID within each study is the stable case identifier. Inputs and observations are UTF-8 TSV with LF line endings. The [SHA-256 inventory](SHA256SUMS) covers the inputs, observations, normalized diagnostics, scripts and package pins. Equality is categorical and exact. The per-study notes document the expectations, options and limitations. The runs and source checks took place on 2027-01-01 JST.

* **Rings.** The generator enumerates direction pairs and ordinary syntax controls from the [OpenSMILES 1.0 rules](https://github.com/opensmiles/OpenSMILES/blob/9240a2887158699503605bc838e1de9a9f7883f4/opensmiles.asciidoc), the examples by xavierholt in issue 14 and the proposed table by johnmay at commit `249fe4ef31032badb75d494063b7f67c71739df3`. The first two groups retain the original example order. Smaller exocyclic and split-chain examples isolate one direction or ring label at a time.
* **Trienes.** The formulas derive from [johnmay’s example](https://github.com/opensmiles/OpenSMILES/pull/15#issuecomment-4382002075). The generator varies substituents and mark placement. The two shortest families remove both rings and keep one branch, enough to separate adding a configuration from losing one. The labels come from following the four-atom paths, independently of the reader results.
* **Redistribution.** The repository's MIT OR Apache-2.0 terms apply to the original generators and measurements. The tables contain generated molecular notations and factual observations, including matching chemical examples credited above. No external corpus, specification prose, discussion text, diagrams or toolkit binaries are redistributed. The upstream specification retains its own GFDL terms.

To regenerate the case tables separately, run the following commands in the environment above. Both generators require a fresh output path.

```sh
python "$scripts/rings/build_cases.py" --output "$work/ring-cases.tsv"
python "$scripts/trienes/corpus.py" --output "$work/triene-cases.tsv"
cmp "$work/ring-cases.tsv" validation/opensmiles_stereo/rings/cases.tsv
cmp "$work/triene-cases.tsv" validation/opensmiles_stereo/trienes/cases.tsv
```
