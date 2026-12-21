# Wedge-defined phosphine stereo

The baseline is commit `cbfad7818cba3ffb7f25050f6e061cbe5f445085`;
the candidate adds the 2D trivalent-phosphorus wedge handling in this PR.
The candidate Python wheel is a local macOS arm64 CPython 3.13 debug build;
its SHA-256 is in `summary.json`. The pinned CIPVS inputs, generated atom
orders, 12 paths, per-process timeout and baseline provenance are documented
in `../2026-12-22-cipvs-seven/README.md`.

Of 168 conditions for the seven priority cases, 84 remained correct, six
changed from stereo loss to correct, 49 remained stereo loss and 29 remained
excluded inputs. The six improvements are VS138 in both atom orders from
V2000, V3000 and CDXML to SMILES. There were no new flips, false assignments,
constitution changes or timeouts. `candidate-seven.jsonl` records the
candidate outcomes and `summary.json` lists each transition. These cases are
development data; excluded inputs are not successes.

On the 552 modeled 3D MOL-to-SMILES conditions, both builds retained 522
correct outcomes and 30 stereo losses. The 24 unmodeled source records remain
excluded. Across three existing PDB-derived development corpora, both builds
had 895 correct outcomes and five pre-existing errors. Per-case results are
in `cipvs-3d.jsonl` and the three PDB JSONL files. These data are not an
independent holdout.

Separate regression fixtures include both enantiomers of two small phosphines
drawn with RDKit, mirror and atom-order changes, identical ligands, isotope
differences, unknown bonds and incoming wedges. The rule requires neutral,
non-aromatic trivalent phosphorus with three single bonds, no implicit H,
and distinguishable ligand signatures after normalizing wedge bond orders.
This is conservative and may leave more complex stereo-dependent ligand
distinctions unassigned; it does not establish complete phosphorus chemistry.
