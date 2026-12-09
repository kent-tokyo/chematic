# Prepare docking ligands, and check them against RDKit

## Problem

A docking pipeline (AutoDock Vina, smina, gnina, ...) usually prepares each
ligand with RDKit: parse the SMILES, add hydrogens, embed one 3D conformer,
compute Gasteiger charges, and hand the result to a PDBQT writer such as
Meeko. Replacing those stages with chematic removes the Python dependency
from a Rust pipeline, but a stage should only move once it gives the same
answer on the same inputs. A silent chemistry change in ligand preparation
shows up later as a plausible-looking but wrong pose.

## The call sequence

The chematic functions below reproduce the RDKit calls named next to them.
Use them in this order; per-atom arrays then line up with RDKit's index for
index (heavy atoms first, then hydrogens, as `AddHs` orders them).

| Stage | RDKit | chematic (Rust) | chematic (Python) |
|---|---|---|---|
| Parse | `Chem.MolFromSmiles(s)` | `chematic::smiles::parse(s)` then `rdkit_parsed_molecule(&mol)` | `chematic.from_smiles(s)` |
| Hydrogens | `Chem.AddHs(m)` | `chematic::chem::add_hydrogens(&base)` | `.rdkit_add_hydrogens()` |
| 3D | `AllChem.EmbedMolecule(mh, randomSeed=42)` | `chematic::threed::rdkit_embed::rdkit_embed_molecule(&mh, &RdkitEmbedOptions { random_seed: 42, ..Default::default() })` | `mh.rdkit_embed(random_seed=42)` |
| Charges | `AllChem.ComputeGasteigerCharges(mh)` | `chematic::chem::gasteiger_charges(&mh)` | `mh.gasteiger_charges()` |

Compute the charges on the explicit-hydrogen molecule. With implicit
hydrogens each heavy atom carries its hydrogens' pooled charge, and a docking
program needs the polar hydrogens as atoms: Vina types hydrogen-bond donors
from them.

A complete Rust example that prints these stages as JSON lines is
[`crates/chematic-3d/examples/ligand_prep_dump.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/examples/ligand_prep_dump.rs).

## Check it on your own inputs

```bash
pip install chematic rdkit numpy

# through the Python wheel
python3 scripts/validation/ligand_prep_rdkit_diff.py \
    --smiles my_ligands.smi --output diff.json

# through the Rust crates your pipeline links
cargo build --release -p chematic-3d --example ligand_prep_dump
python3 scripts/validation/ligand_prep_rdkit_diff.py --smiles my_ligands.smi \
    --chematic-bin target/release/examples/ligand_prep_dump --output diff.json
```

The script compares, per molecule: the explicit-hydrogen graph (atom order,
elements, formal charges, bonds), the RDKit-form SMILES, every Gasteiger
charge, the seeded coordinates, and whether each stereocentre and double
bond the input specifies is perceived the same from chematic's coordinates.
It exits non-zero on a graph, parse, charge or stereo difference, so it can
gate a pipeline's CI. Run it with the RDKit version your pipeline pins.

On 15,000 molecules (rdkit-js 10k and the first 5,000 NCI structures) against
RDKit 2026.09.3 it found no graph, charge or stereo difference, and 99.4% of
seeded conformers identical to RDKit's coordinates; the rest differ by a
median heavy-atom RMSD of 0.009 Å. See the
[record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-09-ligand-prep-rdkit-diff/README.md).

## What none of these stages do

These are properties of the RDKit stages too; moving to chematic does not
change them, and neither tool warns about all of them.

- **Protonation.** The ligand is used as written. A carboxylic acid written
  `C(=O)O` stays neutral; write the charged form yourself.
- **Undefined stereocentres** are resolved by the embedding. The seed makes the
  choice repeatable, not correct. The script reports how many each input has.
- **Missing Gasteiger parameters** (boron, most metals, some hypervalent
  atoms) give non-finite charges in RDKit and chematic alike. Check for them
  before writing a file.
- **One conformer.** `EmbedMolecule` returns one; ring puckers stay as
  embedded during docking.

## Writing PDBQT

`chematic::mol::write_pdbqt` (Python `to_pdbqt`) writes AutoDock atom types,
`HD` for polar hydrogens, and the charges you pass, as a **rigid** body: there
is no `ROOT`/`BRANCH`/`TORSDOF` torsion tree, and non-polar hydrogens are kept
rather than merged. That suits a receptor. For a flexible ligand keep a
ligand writer such as Meeko for this last step.

## Related APIs

- `chematic::smiles::parse_with_limits` — refuse oversized input before work starts
- `chematic::threed::rdkit_embed::rdkit_embed_molecule_with_constraints` — embedding with distance constraints
- `chematic::mol::write_pdbqt_checked` — PDBQT with exact counts and checked fixed widths
