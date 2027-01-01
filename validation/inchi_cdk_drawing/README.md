# V2000 aromatic bonds and CDK InChI overloads

Two synthetic benzene drawings differ only in their six bond order fields.
The alternating control uses 1 and 2. The aromatic example uses 4. Both give
the same Standard InChI and key through direct Molfile conversion (verified
with InChI 1.07.5, 1.07.2 and 1.06).

## Quick reproduction

Use a JDK with source-file launch support (tested with OpenJDK 21 on Linux).
Run in this directory. No Python, native build or upstream dataset is needed.

```sh
set -e
curl -fL https://github.com/cdk/cdk/releases/download/cdk-2.14.1/cdk-2.14.1.jar -o cdk.jar
echo '9b7b9b6b64b7cb0aeb9475ac3584a7ce4226fd922a9ebe8ba3da7b7653af2985  cdk.jar' | sha256sum -c -
java -cp cdk.jar Drawings.java alternating.mol aromatic.mol
```

Each CASE line contains the source name, mode, Standard InChI and key or
ERROR and detail, separated by tabs. The alternating control matches in
all modes. The aromatic drawing gives the following results.

| Mode | CDK 2.8 | CDK 2.14.1 |
| --- | --- | --- |
| direct | match | match |
| one_true | unsupported bond | unsupported bond |
| one_false | match | unsupported bond |
| flags_true | unsupported bond | unsupported bond |
| flags_false | match | match |

The suffix is the value of setIgnoreAromaticBonds. The one mode calls
factory.getInChIGenerator(mol). In 2.14.1 this resolves to a static
method using the default true, even when written through an instance.
The flags mode explicitly passes an empty InchiFlag array to the instance
overload. The direct mode uses JnaInchi.molToInchi. All modes read the
original block afresh. The setter is deprecated in 2.14.1. This isolated
diagnostic restores it and makes no recommendation to change application
defaults. See the [factory source](https://github.com/cdk/cdk/blob/cdk-2.14.1/storage/inchi/src/main/java/org/openscience/cdk/inchi/InChIGeneratorFactory.java).

The JPype 1.8.1 instance invocation with the setting disabled gave the
same match counts as flags_false. A Java one-argument call does not
reproduce those counts on 2.14.1. Spell out overloads in reports.

## Portable cases and observations, version 1

Use Python 3.10+ and a new output directory for each run.

```sh
python3 -m unittest -v
python3 suite.py --out smoke --jar cdk.jar
```

Omit --jar for export only. To reuse the full inputs, supply --source
pointing at a directory containing cases.jsonl and results.jsonl generated
by the chematic InChI interoperability runner. Each reference row must have an input_sha256 matching the UTF-8
Molfile text in cases.jsonl. Regenerate results made before #2678 with
the current run.py before exporting the suite. Only the two
synthetic drawings are distributed here. For CDK 2.8 use CDKdesc.jar from
cdk-pywrapper 1.0.0 (SHA-256 bf28554d321c315bc35bc6a1631cc3345f81e581d93c0d51c5044e75dc121357).

* suite.jsonl is UTF-8 JSON Lines. Each object has integer schema 1, strings
  dataset and id (a unique pair), mol (V2000 block including the title,
  LF through M  END and final LF), sha256 (lowercase digest of UTF-8 mol
  bytes), and expected (two strings in Standard InChI, InChIKey order).
  Preserve blank title lines. Feed only mol to the converter.
* observations.jsonl repeats schema, dataset, id and sha256 with mode and
  status. A match requires exact equality of both strings. match and
  difference carry pair. parse_error and generation_error carry detail.
  Keep the observations for each build separate. Join by dataset, id,
  sha256 and mode. Missing or duplicate results invalidate a run.
* summary.json records jar_sha256 and mode counts. java.log records
  versions and warnings. A warning with a valid pair is scored normally.
  Direct conversion failure aborts the diagnostic. Observed differences
  are reported without failing the run.

## Full run

The reference pairs came from InChI 1.07.5 with empty options on the
[pinned CI SDFs](https://github.com/IUPAC-InChI/InChI/tree/73239043df100a65cfa96ea9b21bd6c3fdb59cca/INCHI-1-TEST/tests/test_library/data/ci).
Of 4,188 inputs, all 2,000 Mcule cases matched in every mode. Both Java
runs were repeated with identical observations per build.

| CDK | Native InChI | direct | one_true | one_false | flags_true | flags_false |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 2.8 | 1.06 | 4188 | 4057 | 4114 | 4057 | 4114 |
| 2.14.1 | 1.07.2 | 4188 | 4059 | 4059 | 4059 | 4116 |

The same 57 cases (including T01, T02 and T03) failed with unsupported
bond type in one_true on both builds. All matched in flags_false.
Two additional cases matched in 2.14.1 (C4v-sp3-parity_calc and D4h-allene).
Of the remaining 72 differences, 37 have different formula layers, 31
differ only in stereo layers and four have other differences. The benchmark
measures pair agreement on these fixtures only.
