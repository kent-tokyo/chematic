# Multiple-axis CIP development reproduction

This exposed, synthetic stress set isolates a subset of multiple-axis CIP
behavior. RDKit 2026.09.3 assigns clockwise atropisomer stereo to every
non-ring aromatic-to-aromatic single bond in each molecule with at least two
such bonds in `rdkit-js-browser-10k-v1.smi`. After CXSMILES round-trip, only
molecules with at least one axial CIP label are retained. These automatically
selected axes are not evidence of physically stable atropisomers.

On macOS arm64, CPython 3.13, using published chematic 1.3.0 and RDKit
2026.09.3 wheels, the regenerated reference is byte-identical to the checked-in
reference. The comparison covers 54 molecules and 91 RDKit labels. Seventy-two
labels match. Of 19 absent labels, 14 are on axes identified by chematic and
five are on axes it did not identify. The atom-element and endpoint/bond-order
graphs match on all 54 inputs. This audit does not establish full stereo or
isotope equivalence. The five unread axes have conflicting wedge directions in
RDKit's own warning output and need separate semantic investigation.

For each of the 14 recognized-axis cases, clearing all other axis stereo
before RDKit CIP assignment also removes the target label. The cases involve
seven two-axis molecules. The independent flip probe tests all four sense
combinations per molecule. These data support development of auxiliary axis
ranking, but neither establish chemical correctness independently of RDKit
nor classify the earlier 759-label difference. The reference is exposed and
must not be used as a holdout.

From the repository root, with the two packages installed:

```sh
python benchmarks/2026-12-06-cip-multiaxis/generate.py /tmp/cip-reference.json
cmp /tmp/cip-reference.json benchmarks/2026-12-06-cip-multiaxis/reference.json
python benchmarks/2026-12-06-cip-multiaxis/compare.py /tmp/cip-reference.json /tmp/cip-classified.json
python benchmarks/2026-12-06-cip-multiaxis/axis_dependency.py /tmp/cip-dependency.json
python benchmarks/2026-12-06-cip-multiaxis/axis_flip_oracle.py /tmp/cip-flips.json
```

The corpus SHA-256 is `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.
The reference SHA-256 is `ad27c22b540ca5ffa181d16f488c837869717d664df36afa73643efb13850e36`.
Compare and dependency results are diagnostic. They deliberately do not fail
when known mismatches remain, so they are not a release gate.

## 2026-12-07 result after auxiliary axes

With axes as auxiliary stereo elements in `chematic-cip` (and no MANCUDE
fractions for all-carbon rings, as RDKit's `SeedTypes`), a local build of
main 37543a76 plus that change gives 91/91 labels equal to RDKit 2026.09.3
on this set (`compare.py`: `{"equal": 91}`). The five axes 1.3.0 did not read
were already read on main before the change. A development check outside
this set, every rdkit-js 10k molecule with a non-ring biaryl bond (897
molecules) with random axis senses for seeds 1-3, compared all R/S, E/Z and
P/M labels: 1.3.1 differed on 14, 14 and 12 molecules, the change on 0.
`scripts/validation/rdkit_stereo_differential.py` counts were identical to
1.3.1 on all four corpora.
