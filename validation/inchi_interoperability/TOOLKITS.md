# Cross-toolkit V2000 integration check

Run from validation/inchi_interoperability after the README's run.py step
with the Rust binary. This opt-in comparison uses the same cases.jsonl and
results.jsonl. The input to each adapter is just the Molfile text. Use a
fresh process for each profile to isolate global settings and native libraries.

Tested on Linux x86-64 with Python 3.12 and OpenJDK 21. In a temporary venv:

```sh
set -e
python -m pip install rdkit==2026.9.3 openbabel-wheel==3.1.1.23 JPype1==1.8.1
python -m pip download --no-deps cdk-pywrapper==1.0.0 -d out
unzip -p out/cdk_pywrapper-1.0.0-py3-none-any.whl CDK_pywrapper/CDKdesc.jar > out/cdk.jar
echo 'bf28554d321c315bc35bc6a1631cc3345f81e581d93c0d51c5044e75dc121357  out/cdk.jar' | sha256sum -c -
for mode in rdkit babel cdk rdkit_raw cdk_aromatic cdk_kekule rdkit_direct cdk_direct
do
    python toolkits.py "$mode" --jar out/cdk.jar 2>"out/$mode.log"
done
python compare_toolkits.py
python -m unittest test_toolkits
```

The wheel supplies a CDK 2.8 jar. JPype invokes the Java APIs directly.
These results apply to the tested builds and settings. In particular this is
not an assessment of the latest CDK release. No toolkit is selected per case.

| Path | inchi / 2188 | mcule / 2000 | Parse failures | Generation failures | Different pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| chematic drawing (1.07.5) | 2188 | 2000 | 0 | 0 | 0 |
| chematic positions | 1888 | 1998 | 0 | 4 | 298 |
| chematic graph | 1816 | 1996 | 0 | 4 | 372 |
| RDKit 2026.09.3 (1.07.3) | 1759 | 1994 | 220 | 15 | 200 |
| Open Babel 3.1.0 (1.04) | 2140 | 2000 | 0 | 0 | 48 |
| CDK 2.8 (JNA-InChI 1.1, InChI 1.06) | 2057 | 2000 | 0 | 57 | 74 |
| rdkit_raw | 1942 | 2000 | 0 | 10 | 236 |
| cdk_aromatic | 2114 | 2000 | 0 | 0 | 74 |
| cdk_kekule | 2057 | 2000 | 0 | 57 | 74 |
| rdkit_direct | 2188 | 2000 | 0 | 0 | 0 |
| cdk_direct | 2188 | 2000 | 0 | 0 | 0 |

The first two numeric columns count exact Standard InChI **and** key matches.
The reference is the direct 1.07.5 call. The chematic rows use the reduced
offline build described in README. The drawing path retains source CTAB
features. The other toolkit paths use their own molecule models. These
measure different routes to the reference, not general chemical accuracy.
RDKit MolBlockToInchi and JNA-InChI molToInchi bypass their toolkit readers
as controls. No equivalent direct control was run for Open Babel.

RDKit uses strict parsing, sanitization and H removal. The raw variant
disables the latter two together. It gained 223 matches but lost 34. Open
Babel reads mol into OBMol and writes inchi and inchikey separately. CDK
uses MDLV2000Reader with silent.AtomContainer and InChIGeneratorFactory.
Warnings with valid output count as generated. Parse failures include
sanitization failures. Generation includes subsequent preparation and key
generation. Detailed profiles are in toolkits.py.

## A small CDK example

For inchi record 1790 (ID T01, six atoms), the default CDK 2.8 factory
reported Unsupported bond type. Setting setIgnoreAromaticBonds(false) before
generation gave WTKZEGDFNFYCGP-UHFFFAOYSA-N and the matching Standard InChI.
All 57 generation failures had V2000 bond type 4. The setting recovered
all 57 without losing a previous match. Calling Kekulization.kekulize on
UNSET bonds without further atom configuration did not recover them.

## Output

The JSONL files store pairs or stage-specific errors. The CSV classifies
each pair with formula differences taking priority, then stereo-only changes
(removing b/t/m/s layers), then other differences. This is a string diagnostic.
The summary also groups the primary RDKit, Open Babel and CDK nonmatches by
overlap. The join rejects duplicate IDs, missing records and ordinal drift.
Each result row also stores input_sha256, the SHA-256 of the UTF-8 Molfile text
supplied to that converter. The join recomputes it from cases.jsonl and rejects
a mismatched or missing digest, so stale or mixed-run files must be regenerated.
The digest binds the input only, not the toolkit version or settings.
Each external profile produced identical JSONL in two runs.
