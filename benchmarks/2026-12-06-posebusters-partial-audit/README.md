# Additional coordinate-blind PoseBusters overlap screening

The [preceding screen](../2026-12-06-posebusters-graph-screen/README.md)
found known graph or scaffold overlap for 137 of 256 PoseBusters ligand
records. It left 118 nonmatches unverified and refused one record whose
tautomer enumeration did not finish. This follow-up adds two **partial,
match-only** checks: raw component scaffolds for previously refused prior
records, and identifiers in two known Platinum split files. It does not score
or expose candidate reference coordinates to the molecular parser.

## Raw component scaffolds

The prior exposure index had 1,106 refused rows. On the pinned RDKit 2026.03.3
screening backend, 993 of these supplied at least one nonempty raw non-chiral
Murcko component scaffold, 92 had no scaffold, and 21 were unavailable. The
993 rows yield 370 distinct keys. This method does not neutralize charges or
enumerate tautomers. Salts are split into components and a matching component
is conservatively treated as possible exposure; a nonmatch proves nothing.
Unknown, unavailable and empty scaffold coverage remains incomplete.

Of the 256 candidate records, 48 match one of these raw keys: 47 were already
excluded by the earlier screen, and the one previously refused candidate is
now a conservative possible-overlap exclusion. The other 118 candidates
remain **unverified**. This does not imply that any of them is independent,
nor does a shared scaffold prove that two molecules are identical.

## Partial identifier check

Candidate PDB and ligand IDs are parsed from the archive member names. They
were compared case-insensitively with the names in the audited Platinum
Diverse split (2,859 rows) and Platinum Complete split (4,548 rows). No
candidate had the same PDB ID, and consequently none had the same PDB/ligand
pair, in either split. The source lists overlap; 7,407 rows are not 7,407
distinct structures. These names and the candidate filenames are identifiers
provided by their sources; they do not independently verify the structures or
coordinate identity. This check covers only those two split files, not all
prior datasets, model parameters, alternate identifiers or all past usage.

## Reproduction and limits

The archive's published MD5 and recorded SHA-256, both split-file SHA-256s,
the prior exposure index and source hashes, the previous candidate screen,
the RDKit wheel and 474 extracted RDKit package files are checked. The
separate [results](results.json.gz) contain hashed filenames, raw scaffold
keys, row-level matches, prior refusal reasons and provenance. Hashes are
linkable and do not anonymize known structures. The original ZIP is not
included. The source MD5 is for download integrity; the recorded SHA-256 pins
the bytes used here.

```sh
python benchmarks/2026-12-06-posebusters-partial-audit/audit.py \
  --archive posebusters_ligands_256.zip --wheel RDKIT_2026_03_3.whl \
  --output /tmp/posebusters-partial-audit.json
python -m unittest discover -s benchmarks/2026-12-06-posebusters-partial-audit -p test_audit.py
```

A repeated run produced byte-identical JSON. A separate check independently
recomputed all 256 filename identifier comparisons and matched raw scaffold
keys against the saved prior keys. Four synthetic tests cover raw component
scaffolds, empty and unsupported graphs, case-normalized identifiers, split
hashes and duplicate names, and archive member validation. The graph screen
uses a screening wheel distinct from the intended conformer comparator.

The remaining 118 records cannot be declared held out until prior-source and
identifier coverage, failed records and model/parameter provenance are
resolved and an unused-source attestation and frozen evaluation protocol are
available. The original preflight manifest is an immutable historical input;
this follow-up does not change its false attestation flags.
