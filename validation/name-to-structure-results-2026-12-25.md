# English name to structure: results against OPSIN (2026-12-25)

Measured once on the held-out data of the
[preregistration](name-to-structure-prereg-2026-12-25.md), with the head of
PR #2513 (`0dba4809`) and OPSIN 2.10.0 (`opsin-cli`, `-osmi`): 75,998 PubChem
names (10,000 molecules each from shards 7 and 33) and 100,000 SureChEMBL
names. These names are now used up and cannot serve as unseen data again.

## PubChem

| Reader | Read | Correct, of all names | Wrong, of names read |
|---|---:|---:|---:|
| OPSIN | 91.21% | 90.62% | 0.64% |
| `name_to_mol` | 95.96% | 95.10% | 0.90% |
| `name_to_mol_report` | 97.62% | 96.26% | 1.40% |

## SureChEMBL

The reference structures were made with OPSIN, so this cannot show that
chematic is better than OPSIN.

| Reader | Read | Correct, of all names |
|---|---:|---:|
| OPSIN | 96.36% | 95.25% |
| `name_to_mol` | 88.45% | 87.64% |
| `name_to_mol_report` | 99.48% | 98.22% |

## Criteria

| Criterion | Result |
|---|---|
| 1. PubChem correct rate above OPSIN (p < 0.01) | Pass |
| 2. PubChem wrong rate not above OPSIN | **Fail.** 0.90% and 1.40% against 0.64%. On names both read, the wrong rates are equal; the difference comes from 238 wrong readings among the 4,432 names OPSIN does not read |
| 3. SureChEMBL: the report reads more names than OPSIN | Pass |
| 4. One-thread speed not below OPSIN | Pass (about 2.2 times as fast) |
