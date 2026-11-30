# FASTA files and one-letter sequences

`chematic_mol::fasta` turns peptide, RNA and DNA sequences into all-atom
molecules and back. It covers Open Babel's `fasta`/`fa`/`fsa` format and
RDKit's `MolFromSequence`, `MolFromFASTA`, `MolToSequence` and `MolToFASTA`.
Results are [`AnnotatedMolecule`](metadata-preserving-edits.md) documents,
so the residue labels survive renumbering, extraction and other edits.

| Rust | Python (`AnnotatedMol`) | WASM (`AnnotatedMolHandle`) |
|---|---|---|
| `sequence_to_molecule(seq, flavor)` | `from_sequence(seq, flavor=0)` | `from_sequence(seq, flavor)` |
| `read_annotated_fasta(text, flavor, input)` | `from_fasta(text, flavor=0, input=0)` | `from_fasta(text, flavor)` |
| `molecule_to_sequence(doc)` | `to_sequence()` | `to_sequence()` |
| `write_annotated_fasta(docs)` | `to_fasta(docs)` → `(text, omitted)` | `to_fasta_json()` → `{"text", "omitted"}` |

## Flavors

Python and WASM take RDKit's integer flavor; Rust uses `SequenceFlavor`
(`SequenceFlavor::from_rdkit_flavor(n)` converts).

| RDKit flavor | `SequenceFlavor` | Letters |
|---|---|---|
| 0 | `Protein` | 20 standard amino acids, either case, all L |
| 1 | `ProteinLowercaseD` | upper case L, lower case D (`a` → `DAL`) |
| 2–5 | `Rna { cap_5, cap_3 }` | `A C G U T`; 3 adds a 5′ phosphate, 4 a 3′ phosphate, 5 both |
| 6–9 | `Dna { cap_5, cap_3 }` | `A C G T U`, with the same caps |

## What the molecule carries

Atoms are heavy atoms with implicit hydrogens and tetrahedral stereo, in
RDKit's order: each residue's atoms in PDB order, the peptide `OXT` after the
last residue, the 3′ cap as residue `2PO`. Each atom has the properties
`pdb:atom_name` (`CA`, `O5'`), `pdb:residue_name` (`ALA`, `DAL`, `A`, `DA`,
`2PO`), `pdb:residue_number` (from 1) and `pdb:chain_id` (`A`), and the
source reference `(input, residue ordinal)`. A FASTA header becomes the
molecule property `_Name`.

## Reading

- Every `>` record becomes its own molecule. A file without a header is one
  untitled record. Lines starting with `;` are comments.
- Whitespace inside sequence lines is ignored, and one trailing `*` (stop) is
  accepted.
- A letter with no residue for the flavor (`X`, `B`, `Z`, digits, `F` in a
  nucleic acid, …) is refused with `FastaError::UnknownResidue` naming its
  record, line and column. Empty records, text after `*`, and sequence lines
  before the first header in a file that has headers are refused too.
- `FastaLimits` caps residues per record and records per file (100,000 each
  by default).

## Writing

`molecule_to_sequence` walks atoms in index order and starts a residue
whenever the chain, residue number or residue name changes. Standard names
give their letter, D-amino acids the lower-case letter, unknown names `X`;
`2PO` and unlabelled atoms add nothing, as in RDKit. `write_annotated_fasta`
writes `>` + `_Name` and the sequence on one line, byte-identical to RDKit's
`MolToFASTA`; a document without residue labels is refused instead of
writing an empty record. `omitted` lists conformers, S-groups, other molecule
properties and other atom or bond properties.

## Checked against RDKit

`scripts/validation/fasta_sequence_rdkit.py` builds random sequences for all
ten flavors plus every single residue and compares chematic with RDKit's
`MolFromSequence`: graph (RDKit canonical SMILES of chematic's output), the
element, atom name, residue name and residue number of every atom in order,
and `MolToSequence`. The record is
[fasta-sequence-rdkit-2026-11-30](https://github.com/kent-tokyo/chematic/blob/main/validation/fasta-sequence-rdkit-2026-11-30.md).
Residue templates in `crates/chematic-mol/src/fasta/templates.rs` are
generated from RDKit by `scripts/generators/gen_fasta_templates.py`.

Differences from RDKit 2026.09.2 that are intentional:

- `MolFromFASTA` reads only the first record and crashes (segmentation fault)
  on a second `>` header; chematic reads every record.
- `MolFromFASTA(">x\nA C\n")` returns a broken two-fragment molecule with an
  aldehyde; chematic ignores the space.
- `MolFromFASTA(">x\nAC*\n")` crashes; chematic accepts the stop marker.

Not covered: HELM, modified or non-standard residues, 3D coordinates (Open
Babel's FASTA reader builds a helix), and line wrapping on output.
