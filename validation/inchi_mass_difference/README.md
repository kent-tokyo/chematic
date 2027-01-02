# V2000 relative isotope masses

For a one-atom Ni record, the InChI CLI gives the same identifier for
an atom-line mass difference of +1 and an explicit `M  ISO` of 60.
Setting the absolute mass to 59 gives a different identifier. In 1.07.5
these end in `/i1+1` and `/i1+0`, respectively.

[Reference masses](bases.csv) are the mass numbers read from +1 inputs,
minus one. [Individual cases](cases.csv) contain both the input fields and
observed mass numbers. These are compatibility measurements, not a proposed
universal isotope table.

## Which column does the CLI use?

Both v1.07.5 and [dev at 7323904](https://github.com/IUPAC-InChI/InChI/tree/73239043df100a65cfa96ea9b21bd6c3fdb59cca)
matched the following counts. We compared complete identifiers **within**
each build, pairing each +1 record with an explicit mass of reference + 1.
The two builds can produce different prefixes.

| Reference | Matches | Mismatches |
| --- | ---: | --- |
| Measured CLI base, equal to nAtMass | 118/118 | None |
| [InChI attachment](https://github.com/user-attachments/files/33866503/inchi_base_isotope.txt), equal to nNormAtMass | 87/118 | See issue_InChI in bases.csv |
| [SciTegic attachment](https://github.com/user-attachments/files/33866557/scitegic_base_isotope.txt) | 105/114 | Dy, Lr, Db, Sg, Bh, Hs, Mt, Ds, Rg |
| [MDL attachment](https://github.com/user-attachments/files/33866502/mdl_base_isotope.txt) | 101/103 | Tc, Es |

The last two rows compare the measured bases numerically against the
published lists, joined by symbol. We did not run the proprietary programs.
Missing entries are blank. The lists come from the V2000 relative mass
discussion in the InChI tracker (issue 288).

The [Ni row](https://github.com/IUPAC-InChI/InChI/blob/73239043df100a65cfa96ea9b21bd6c3fdb59cca/INCHI-1-SRC/INCHI_BASE/src/eldata.c#L44)
contains 59 and 58. The [M ISO reader](https://github.com/IUPAC-InChI/InChI/blob/73239043df100a65cfa96ea9b21bd6c3fdb59cca/INCHI-1-SRC/INCHI_BASE/src/mol_fmt1.c#L1308)
converts absolute labels to differences using [get_atomic_mass](https://github.com/IUPAC-InChI/InChI/blob/73239043df100a65cfa96ea9b21bd6c3fdb59cca/INCHI-1-SRC/INCHI_BASE/src/util.c#L811),
which reads nAtMass. The identifier suffix alone cannot establish the
absolute reference.

## Fixture

Each of 118 elements has offsets -3 through +4, skipping three nonpositive
H results. Four controls per element use the InChI attachment value B
with explicit masses B, B+1, B+2 and B+2 with an atom-line offset of +1.
Some redundant fields agree. All 472 explicit masses were preserved.
In the result columns, 0 means unlabeled. The two blank InChI cells are
the rejected H +3 and +4 records. These probe the file format without
assuming that all labels are physically meaningful.

The chematic column records [4e2039d](https://github.com/kent-tokyo/chematic/commit/4e2039d4f58aef56c8f47832edf8dc359b57e21b).
The chematic_2699 column records [96a7978](https://github.com/kent-tokyo/chematic/commit/96a79781974ac65e20864661e1a4e511fa57b0d4).
Only the seven nonzero relative-only Tl records change. The latter uses
205 as the most abundant isotope, while the InChI CLI uses 204 as its base.

## Replay

Run here with Python 3.10 or later. No network calls or external packages
are needed for the first command. It checks internal consistency and writes
the original 1,413 SDF inputs. Each optional CLI run also appends 118
independent absolute controls in a temporary directory. Output is joined
by structure number so that rejected records do not shift subsequent rows.

```sh
python3 check.py --sdf /tmp/relative.sdf
python3 check.py --inchi /path/to/release/inchi-1 --inchi /path/to/dev/inchi-1
python3 check.py --cdk /path/to/cdk.jar
cargo build
python3 check.py --probe target/debug/v2000-mass-probe
```

For a checkout containing the Tl fix, add `--column chematic_2699` to the
last command. The Rust probe calls parse_mol from the local checkout.
The CDK command checks all three other readers together. Versions used
were Python 3.12, RDKit 2026.09.3 (sanitization off), openbabel-wheel
3.1.1.23 (runtime reports 3.1.0), JPype1 1.8.1, Java 21 and CDK 2.14.1
(bundle JAR). The CLI uses -OutputSDF for mass numbers and -AuxNone for
identifier comparisons. With GCC 14 in INCHI-1-SRC/INCHI_EXE/inchi-1/gcc
we built v1.07.5 with `make permutation_util.o && make LINKER_OPTIONS=permutation_util.o`
and dev with `make C_COMPILER='gcc -D_GNU_SOURCE'`.
