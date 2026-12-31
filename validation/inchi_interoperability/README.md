# Standard InChI integration check

Run from this directory with Python 3.10+, Cargo and a C compiler on Linux.
This opt-in validation package has its own workspace. It uses the checkout's
native-inchi feature. Leave CHEMATIC_INCHI_SYSTEM_LIB unset for the vendored build.

```sh
python3 -m unittest -v
cargo build --release --target-dir target
python3 run.py --binary target/release/inchi-interop
python3 audit.py
```

The first run downloads two compressed SDFs. The audit additionally downloads
two SQLite databases. Files are cached under data/ and verified by SHA-256.
To run offline, put the four files from the
[pinned upstream directory](https://github.com/IUPAC-InChI/InChI/tree/73239043df100a65cfa96ea9b21bd6c3fdb59cca/INCHI-1-TEST/tests/test_library/data/ci)
in data/ with their original names. No upstream datasets are bundled.

## Contract

* Run `python3 run.py` without a binary for extraction only. Each line of
  out/cases.jsonl has dataset, record (one-based), id (string) and mol.
  Join on (dataset, id). The extractor handles these V2000 fixtures only.
  It reads ID or Mcule_ID by name, preserves blank title lines, normalizes
  CRLF to LF, decodes legacy text as Latin-1 and keeps the block through M  END.
* With a binary, out/results.jsonl adds reference, graph, positions and status
  to the identifiers. Each output pair is [InChI, InChIKey] or ["ERROR", detail].
  A worker failure is recorded separately and fails the run. Each process
  receives one block and has a 30 second timeout. Adjust concurrency with --jobs.
* The reference is MakeINCHIFromMolfileText with empty options (success or
  warning). Both chematic paths parse the same block with parse_mol_with_coords_3d.
  Only positions passes the original XYZ triples to standard_inchi_with_positions.
  Graph uses standard_inchi after parsing, so coordinate-based perception may
  already have occurred. All three use the same native library and key function.
* out/summary.json counts exact matches of **both** strings, differences and
  failures. Differences are observations, not a CI failure. This does not test
  AuxInfo, warning equivalence, other toolkits or chemical correctness.
* audit.py joins the saved upstream regression outputs by ID and checks direct
  generation against entries labelled InChI=1S. Other prefixes are reported
  separately. The main comparison retains every input, including all three
  upstream regression exceptions.

## Initial run

Source d346f380a575cd1915bb78f3cb0f2bc13ab78ad0 (1.4.1), vendored InChI
1.07.5. The local run used a reduced offline Rust build of the reader,
perception and native generation modules, with the vendored C sources built
by GCC. The complete workspace build was not exercised. Two runs produced
byte-identical results.jsonl.

| Dataset | Path | Inputs | Matches | Different InChI | Generation errors |
| --- | --- | ---: | ---: | ---: | ---: |
| inchi | graph | 2188 | 1816 | 368 | 4 |
| inchi | positions | 2188 | 1888 | 296 | 4 |
| mcule | graph | 2000 | 1996 | 4 | 0 |
| mcule | positions | 2000 | 1998 | 2 | 0 |

No parse errors or key-only differences. Direct output agreed with all 3739
standard SQLite pairs. The other 449 stored pairs used InChI=1BB.

Passing coordinates gained 76 matches and lost two (see
`_Tech_Man_Figure26.#006` and `cumulenes-c.#004`). Both paths reported
KekulizationFailed for rad-07, T20, T40 and T43. The two remaining Mcule
differences (7906123102 and 7145741740) involve the hydrogen layer.
Investigate these cases before changing generation defaults.
