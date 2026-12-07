# Stereo through drawing-format conversions (2026-12-08)

Protocol: [PROTOCOL.md](PROTOCOL.md) (pre-registered unseen set, run by
`.github/workflows/drawing-format-stereo-holdout.yml`). Harness:
`scripts/validation/drawing_format_stereo_roundtrip.py`.

## Development set (exposed)

rdkit-js-browser-10k-v1, molecules with stereo in RDKit's canonical SMILES
(1,687; 1,674 expressible by RDKit's own MOL round trip), RDKit 2026.9.3,
Linux x86-64 cloud host. Mismatches over expressible molecules:

| Lane | chematic 1.3.2 (PyPI) | this change |
|---|---:|---:|
| SMILES -> CDXML | 0 | 0 |
| SMILES -> CDX -> CDXML | 2 | 0 |
| CDXML -> CDXML | 2 | 0 |
| SMILES -> MOL | 0 | 0 |
| MOL -> CDXML | 2 | 0 |
| CDXML -> MOL | 24 | 0 |

"This change" was measured through the Rust hub with the same six paths
(the Python harness on the candidate wheel runs in the workflow). The four
bridgehead-nitrogen examples of the 1.3.2 review (two enantiomers each of
two amines) are 0/4 on CDX -> CDXML in 1.3.2 and 4/4 now.

The 1.3.2 failures were: undeclared C=N / C=C drawn on file coordinates
without "either" (RDKit then reads E/Z from the drawing; 2 per CDXML lane),
and a neighbouring stereocentre's wedge taken as the E/Z marker of an
exocyclic double bond (CDXML -> MOL, 22 rapamycin analogues).

## Unseen set (pre-registered): condition NOT met

Run [47930958608](https://github.com/kent-tokyo/chematic/actions/runs/47930958608)
on commit 77940d4c (2026-12-07), RDKit 2026.9.3. Fetched 1,402 components
released 2025-07-01..2025-12-31 (15 unparsed, 7 element skipped); 757 carry
stereo, 756 expressible. Mismatches over expressible molecules (no errors in
either arm):

| Lane | chematic 1.3.2 (PyPI) | commit under test |
|---|---:|---:|
| SMILES -> CDXML | 1 | 1 |
| SMILES -> CDX -> CDXML | 6 | 2 |
| CDXML -> CDXML | 6 | 1 |
| SMILES -> MOL | 1 | 1 |
| MOL -> CDXML | 6 | 2 |
| CDXML -> MOL | 2 | 1 |

The two molecules left for the commit under test:

- `R3U` (steroid acylsulfonamide): one ring-fusion centre written without a
  wedge in every lane, including SMILES -> MOL (the direct writer's layout
  leaves that centre undrawable; not a rewrite issue).
- `A1CCE` (bridged `[N@]` in a fused azabicycle): SMILES -> CDX -> CDXML
  and MOL -> CDXML lose the nitrogen (the rewrite path on file coordinates);
  the direct and CDXML -> CDXML/MOL lanes keep it.

The condition (zero mismatches in every lane) is not met. Both molecules are
now exposed and are used only as development cases; a new unseen set is
needed before any claim.

## Unseen set v2 (pre-registered, [PROTOCOL-v2.md](PROTOCOL-v2.md)): condition NOT met

Run [47938624726](https://github.com/kent-tokyo/chematic/actions/runs/47938624726)
on commit 88c14746, RDKit 2026.9.3. 1,876 components released
2025-01-01..2025-06-30; 1,198 carry stereo, 1,194 expressible. Mismatches
(no errors in either arm):

| Lane | chematic 1.3.2 (PyPI) | commit under test |
|---|---:|---:|
| SMILES -> CDXML | 1 | 1 |
| SMILES -> CDX -> CDXML | 6 | 1 |
| CDXML -> CDXML | 6 | 1 |
| SMILES -> MOL | 1 | 1 |
| MOL -> CDXML | 6 | 1 |
| CDXML -> MOL | 1 | 1 |

One molecule left, `A1EB6` (rhodamine-type dye): its iminium C=N+ has no
declared E/Z, but the nitrogen carries two mirror-image bridgeheads that
chematic counted as equal substituents, so the bond was not written "either"
and RDKit read E/Z from the drawing. Fixed afterwards (stereocentres now
make substituents distinct for "either" marking); A1EB6 is a development
case from here on. Next: [PROTOCOL-v3.md](PROTOCOL-v3.md).

## Unseen set v3 (pre-registered, [PROTOCOL-v3.md](PROTOCOL-v3.md)): condition MET

Run [47943746853](https://github.com/kent-tokyo/chematic/actions/runs/47943746853)
on commit d7ac4253, RDKit 2026.9.3. 1,281 components released
2024-07-01..2024-12-31; 711 carry stereo, 710 expressible. Mismatches (no
errors in either arm):

| Lane | chematic 1.3.2 (PyPI) | commit under test |
|---|---:|---:|
| SMILES -> CDXML | 0 | **0** |
| SMILES -> CDX -> CDXML | 4 | **0** |
| CDXML -> CDXML | 4 | **0** |
| SMILES -> MOL | 0 | **0** |
| MOL -> CDXML | 4 | **0** |
| CDXML -> MOL | 1 | **0** |

Zero mismatches and zero errors in every lane: the pre-registered condition
is met on the third unseen set. v1 and v2 stay published above as failures.
