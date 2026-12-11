# Open Babel issue reproducer set

`cases.jsonl` holds 92 conversion cases built from 75 issues in the
[Open Babel issue tracker](https://github.com/openbabel/openbabel/issues)
(retrieved 2026-12-10). Each case is a small structure re-expressed from an
issue (a SMILES, a 2-atom molfile or a 2-atom CML document) and a conversion
path. The issue author's report is the reason the case exists; the case does
not copy any file from the issue.

| Field | Meaning |
| --- | --- |
| `id`, `issue`, `url` | Case name and the Open Babel issue it comes from |
| `input_format`, `input` | `smi`, `rsmi` (reaction SMILES), `mol` or `cml`, and the text |
| `path` | Formats the structure goes through before it is read back as SMILES |
| `expected_smiles` | Only where the input is not SMILES: the structure the input means |
| `note` | What the issue reports going wrong |

## Referee

`scripts/validation/openbabel_issue_repros.py` takes every case through each
tool and back to SMILES. RDKit 2026.09.3 is the referee: the RDKit canonical
SMILES of the result must equal that of the input (reactions: each side's
sorted components, atom maps kept). Outcomes are `preserved`, `changed` (a
structure came back but a different one) and `error` (the tool refused or
failed, which is explicit rather than silent). chematic runs each hop as
`convert --checked --policy report_only`, so a hop the default strict policy
would reject marks the case as flagged: a flagged change is not silent.

Three issue structures were left out because the referee cannot grade them:
`[H-][Al+3]([H-])[H-]` (issue 2625) and the 7-membered `n1[cH][cH]n[cH][cH][cH]1`
(issue 2733) do not sanitize in RDKit, and in issue 2319 RDKit and Open Babel
both drop one of two ring-closure E/Z marks the issue author reads as defined.

## Result (2026-12-11)

Record: [`openbabel-issue-repros-2026-12-11.json`](../results/openbabel-issue-repros-2026-12-11.json).
chematic built from this branch; Open Babel 3.2.1 (PyPI `openbabel`), whose
drawing outputs get `--gen2D` from SMILES as Open Babel needs.

| Tool | Preserved | Changed | Error | Silent changes |
| --- | ---: | ---: | ---: | ---: |
| chematic | 90 | 1 | 1 | 0 |
| Open Babel 3.2.1 | 77 | 11 | 4 | 11 |

- chematic changed: an allyl radical's alkene E/Z through SDF (issue 2575;
  flagged by the check: chematic's E/Z perception does not rank a CH2
  radical against CH3).
- chematic error: a reaction written as CDXML (issue 2703): the hub writes
  one structure per CDXML file and refuses a reaction instead of dropping
  its roles.
- Open Babel errors are its three CDX outputs (Open Babel reads CDX but
  does not write it) and the `[Zn]` with ten hydrogens (issue 2344).

Running the set found two chematic bugs, fixed with it: a bare `[K]`/`[Na]`
written to a molfile read back as `[KH]`/`[NaH]` (issue 340), and
`convert --checked` on a reaction format wrote an inconsistent RXN (now
refused).

## Run

```bash
cargo build --release -p chematic-cli
pip install rdkit==2026.9.3 openbabel==3.2.1
python scripts/validation/openbabel_issue_repros.py \
  --chematic target/release/chematic --obabel "$(command -v obabel)" \
  --output openbabel-issue-repros.json
```
