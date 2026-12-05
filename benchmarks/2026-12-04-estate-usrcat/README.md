# Initial E-State and USRCAT measurements

This is an intermediate result. None of the six corpus/API combinations met
the requested 7x target.

Base commit: 0b168248c0cedaa630399f72eb3e2c0eef37a495.
Candidate commit: 5e02f7751d247fe96243b3f12d6b758234c87789.
The 20 paired fresh-process measurements and fixture hashes are in
`paired-initial.json`. Each process parsed the full input before timing one
call per molecule. The output digest covers every result and parse error.
Peak RSS includes parsing, Python and retained results, and is reported in
the native `getrusage` units (bytes on the macOS host).

The run used macOS arm64 and Python 3.13.6. Wheel SHA-256:

- Base: d79209f456ed5255dc3723221c08d70e26b9b2a2da2a4f363523b3eae910e59a
- Candidate: 816a0b042b073e84659953c7b698638470ce03550b1824241b1cd5be179d8ea8

Run `scripts/benchmarks/bench_estate_usrcat_full_paired.py` with separately
extracted baseline and candidate wheels to reproduce the comparison.

A separate 20-pair measurement in `small-chain8.json` uses 31 freshly
parsed eight-carbon chains per sample, with eight repetitions. It compares
the same base wheel against candidate code d501d7c0, wheel SHA-256
1c3333bc88824d2c18a1110c35075aa3734307ca31166f82a5f4b3574677ee11.
This is one synthetic small-molecule workload, not evidence for every small
molecule. The worker is `scripts/benchmarks/bench_estate_usrcat.py`.

The second full-fixture run in `paired-second.json` compares the same base
against candidate commit 9daaae6187610ee26f8daa2f44e9648937146a81, wheel
SHA-256 0599b3c549b03d2a1ae5133922fc5ce090b8bf79ce34c6b80179ce3963727bc7.
It used the same host, Python version and 20-pair methodology. All outputs
matched and the 7x criterion remained unmet.

The third full-fixture run in `paired-third.json` compares the same base
against candidate commit 1df2c23561ec3245a0024213960dea1208c76138, wheel
SHA-256 c51a21bc09f6eed407b7ef2bda99bd755b51f3ab0015e0ed12c5e1660248007e.
It used the same host, Python version and 20-pair methodology. All outputs
matched, and all six cases remained below the 7x target.

The fourth full-fixture run in `paired-fourth.json` compares the same base
against candidate commit 8c4bcc5bfe891131ffa0c578eec419a71ba6bbd7, wheel
SHA-256 d0df1d40c5a8e0228fd086eb5369d110a48ca814cb826e2d6c53fd3a9f2e2445.
The host, Python version and 20-pair methodology are unchanged. All outputs
matched; all six cases remained below the 7x target. Median whole-process
peak RSS was 16 KiB higher for ChEMBL E-State VSA and lower in the other five
cases. This small difference does not establish whether the increase is noise.

The fifth full-fixture run in `paired-fifth.json` compares the same base
against candidate commit 873f7530017643abd0f75c33aff32e9e2314d213, wheel
SHA-256 300a923911eabd22edc8f06b26317a2feed0c52fc4d0ea2bdd31645ccde5c048.
The host, Python version and 20-pair methodology are unchanged. All outputs
matched; all six cases remained below the 7x target.

The sixth full-fixture run in `paired-sixth.json` compares the same base
against candidate commit 0a403040e1845df085e3db06587f30e884282bf2, wheel
SHA-256 dcf3ec757249a04b6217113aadf2a94866e1b82d96c888f56bffc5a7bbc00508.
The host, Python version and 20-pair methodology are unchanged. All outputs
matched; all six cases remained below the 7x target.

`small-chain8-latest.json` repeats the eight-carbon-chain workload with the
candidate wheel from the sixth run. All results matched; median paired
speedups for E-State indices, E-State VSA and USRCAT were 3.021x, 2.522x and
3.382x. This single synthetic workload does not establish performance for
all small molecules.

The seventh full-fixture run in `paired-seventh.json` compares the same base
against candidate commit 577f1db543edaeb6dccc16372bc26d17b8bfc38a, wheel
SHA-256 0b72b2dc161898240cea3db7a6c65e69db2691796bafe32ef9dbc8aba2442996.
The host, Python version and 20-pair methodology are unchanged. All outputs
matched; all six cases remained below the 7x target.

The eighth full-fixture run in `paired-eighth.json` compares the same base
against candidate commit 821f2a1acace1e979a5bafcda407f07478d628ea, wheel
SHA-256 37f9dbee37e01afef7b61cef3634a804f90305ef65b22953a646acc623207d9f.
The host, Python version and 20-pair methodology are unchanged. All outputs
matched; all six cases remained below the 7x target.

The ninth full-fixture run in `paired-ninth.json` compares the same base
against candidate commit ecaf6b4f23c9c6aee3e5ff583694af8c5f019e67, wheel
SHA-256 60b27df0bb900b06c659a5eca14f427e53b68714423659ae72eda20f68c7389c.
The host, Python version and 20-pair methodology are unchanged. All outputs
matched; all six cases remained below the 7x target.

The tenth full-fixture run in `paired-tenth.json` compares the same base
against candidate commit 112830001b5bc16c4a654a00399cf44a7114946f, wheel
SHA-256 6564c6cf6d50058764501994ddb83c247c816773eac594d58ca1ca0a2fad1f73.
The host, Python version and 20-pair methodology are unchanged. All outputs
matched; all six cases remained below the 7x target.

A separate bitwise output check compares the base and tenth-run candidate
wheels on all 10,000 records in `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`
(fixture SHA-256 f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f).
Both parsed all records with no errors and produced digest
`e6d1d4fe10a369105e4aaaed4bdf1a8ed210824dc3465758acc7878e0881e2bf`.
Run `scripts/benchmarks/check_estate_vsa_10k.py` with each extracted wheel on
`PYTHONPATH` from the repository root to reproduce the output comparison.

`small-chain8-tenth.json` repeats the eight-carbon-chain workload with the
candidate wheel from the tenth full-fixture run. All results matched. Median
paired speedups for E-State indices, E-State VSA and USRCAT were 2.991x,
2.516x and 3.365x. This remains one synthetic small-molecule workload.

`small-mixed-tenth.json` compares the base and tenth-run candidate on a batch
of 12 small molecules, repeated 20 times per sample. The workload includes
aromatic and non-aromatic rings, heteroatoms, a disconnected input and small
chains. Twenty alternating pairs gave median speedups of 1.912x, 2.008x and
1.957x for E-State indices, E-State VSA and USRCAT, with matching outputs.
The aggregate does not rule out a regression for an individual input. The
worker is `scripts/benchmarks/bench_estate_usrcat_small_mixed.py`.

`small-individual-tenth.json` measures the same 12 small inputs separately,
using ten alternating fresh-process pairs for each input and API. All output
digests matched. The minimum median speedups were 1.178x, 1.071x and 1.370x;
the minimum bootstrap lower 95% bounds were 1.156x, 1.029x and 1.336x.
This covers these 12 inputs, not all small molecules. The worker is
`scripts/benchmarks/bench_estate_usrcat_small_one.py`.

The eleventh full-fixture run in `paired-eleventh.json` compares the same base
against candidate commit 9ef8ce11c6d1d9468b2726bf9b695066eb144b8e, wheel
SHA-256 5102c45224a5935a4f20c078b887c7b0ce51e6272fe2b9ba765c2f88eccb6933.
The host, Python version and 20-pair methodology are unchanged. All outputs
matched; all six cases remained below the 7x target.

`small-usrcat-individual-eleventh.json` repeats the per-molecule USRCAT
comparison for the eleventh-run candidate. Each of the 12 inputs matched the
base output; the smallest median speedup was 1.366x (bootstrap lower bound
1.355x). The other two APIs are unchanged from the tenth-run candidate.

The twelfth full-fixture run in `paired-twelfth.json` compares the same base
against candidate commit e2a60276014b3d1ddb5139f0d802878ebef68be4, wheel
SHA-256 7afd097999d5a9dad1f117d9a369bb21780b3926172a80aeda78095a1fd0f3e9.
The host, Python version and 20-pair methodology are unchanged. All outputs
matched; all six cases remained below the 7x target. `paired-heavy-mask-direct.json`
records 25 alternating fresh-process pairs against candidate `9ef8ce11` for
E-State indices and E-State VSA; this isolates the heavy-atom-mask change.

The same independent 10,000-input E-State VSA comparison was repeated for the
twelfth-run candidate `e2a60276` against the base. All 10,000 parsed with no
errors and produced the same digest shown above.

`small-estate-individual-twelfth.json` repeats the individual small-input
comparison for the twelfth-run candidate on E-State indices and E-State VSA.
All 12 inputs matched the base output; the minimum median speedups were
1.193x and 1.079x, with bootstrap lower 95% bounds 1.150x and 1.059x.
USRCAT is unchanged from the eleventh-run candidate.

The thirteenth full-fixture run in `paired-thirteenth.json` compares the base
against candidate commit c59aed46, wheel SHA-256
36ad7da7e070ee1a9a07a5b9deba215e399204f666f9bc5eebf3bba9a4c28a40. ChEMBL
USRCAT was 7.124x (bootstrap lower 95% bound 7.096x); the five remaining
cases did not reach 7x. Median whole-process peak RSS rose 24 KiB for ChEMBL
E-State VSA; this does not distinguish noise from a real increase.

The fourteenth full-fixture run in `paired-fourteenth.json` compares the base
against candidate commit 17afdfeb, wheel SHA-256
7f1c1f04a28165c2f8864514099f3121747f243c9c9dd07ae717e8d5c56bd651. All
outputs and parse outcomes matched; no case met the 7x lower-bound criterion.
Median whole-process peak RSS did not increase in the six cases. ChEMBL
USRCAT was 6.975x (lower bound 6.706x), so the previous run alone does not
establish a stable 7x result. `paired-medium-direct.json` compares 25 paired
processes with the twelfth-run candidate: ChEMBL USRCAT improved 1.044x
(lower 1.029x), NCI 1.011x (lower 0.994x).

`small-usrcat-individual-fourteenth.json` compares the same 12 small inputs
individually with the base on the fourteenth-run wheel, using ten alternating
process pairs. All output digests matched; the minimum median speedup was
1.385x and the minimum bootstrap lower bound was 1.325x. These inputs do not
prove the absence of regressions for every small molecule. In separate native
first-call experiments, synthetic long chains, a long bicyclic tail and a
disconnected multi-cycle graph ran roughly 7–9% slower than the twelfth-run
candidate, although the guarded shortcut avoids the much larger regression
of an unguarded medium-graph traversal.

The fifteenth full-fixture run in `paired-fifteenth.json` compares the base
against candidate commit 42c7e545, wheel SHA-256
f4b9a66f8c091e4c8c80d1f1dc5b508b9cbfc35117f6c01eb440c2cd9f1381a7. All
outputs and parse outcomes matched. ChEMBL USRCAT was 7.070x (bootstrap
lower 95% bound 7.042x); the other five cases did not meet the 7x criterion.
The preceding run fell below 7x, so repeated conditions still matter. Median
whole-process peak RSS rose 16 KiB and 24 KiB for ChEMBL E-State indices and
VSA, respectively, and fell for the other four; measurement noise has not been
ruled out. `paired-degree-two-direct.json` compares 30 paired processes to
the fourteenth candidate, with USRCAT speedups of 1.002x (lower 0.999x) and
1.006x (lower 1.000x) on ChEMBL and NCI.

`small-usrcat-individual-fifteenth.json` records ten paired processes per
small input. All 12 matched the base output; the minimum median speedup was
1.370x and the minimum bootstrap lower bound was 1.357x. This does not cover
all small molecules. `synthetic-native-fifteenth.json` records 21 paired
native first-call runs against the twelfth candidate, each with ten batches
of 500 freshly parsed copies; parsing was outside the timer. The inputs were
96-carbon chain, `C1CC2CCC1C2` followed by 89 carbons, and two disconnected
`C1CC2CCC1C2` components followed by an 82-carbon chain. Their median ratios
were 0.987x, 0.981x and 0.954x respectively. The native example
`crates/chematic-chem/examples/estate_perf_probe.rs` supplies the measured
operation; comparisons use release builds and a simple floating checksum.

The sixteenth full-fixture run in `paired-sixteenth.json` compares the base
against candidate commit ed66773e, wheel SHA-256
895be4dcfd7814f472590c4cd8571e8d270e6c43eaa0fe72986b7df8edba5c20. All
outputs and parse outcomes matched; none of the six cases met the 7x
lower-bound criterion. Median whole-process peak RSS fell in all six.
`paired-fused-h-direct.json` compares 25 paired processes to candidate
`42c7e545`: E-State indices improved 1.026x and 1.044x on ChEMBL and NCI
(lower bounds 1.013x and 1.018x), while E-State VSA improved 1.027x and
1.017x (lower bounds 1.017x and 1.011x).

`small-individual-sixteenth.json` records ten paired processes for each of
the 12 small inputs and all three APIs. All output digests matched. The minimum
median speedups were 1.287x, 1.139x and 1.390x for E-State indices, E-State
VSA and USRCAT; the minimum bootstrap lower bounds were 1.263x, 1.098x and
1.369x. This does not cover all small molecules. The independent 10,000-input
E-State VSA check again produced the base digest
`e6d1d4fe10a369105e4aaaed4bdf1a8ed210824dc3465758acc7878e0881e2bf`
with no parse errors.

The seventeenth full-fixture run in `paired-seventeenth.json` compares the base
against candidate commit 173bfcc3, wheel SHA-256
9c611bea6d8ca817096bc9a30e8e33f8954341d498cc5c9a38bff4ce245a76f7. All
outputs and parse outcomes matched. No case met the 7x lower-bound criterion:
ChEMBL USRCAT was 7.049x (lower 6.9994x). Median whole-process peak RSS was
unchanged for ChEMBL E-State VSA and lower in the other five cases.
`paired-uniform-direct.json` compares 30 process pairs with `ed66773e` for the
E-State APIs; ratios ranged from 1.003x to 1.011x and the lower bounds from
0.998x to 1.003x, so the corpus-wide benefit is small and partly uncertain.

`small-estate-individual-seventeenth.json` and
`small-usrcat-individual-seventeenth.json` record ten pairs per input and
API. The 12 tested small inputs matched, with minimum median speedups of
1.498x, 1.278x and 1.391x and minimum bootstrap lower bounds of 1.488x,
1.199x and 1.373x. Other small molecules remain untested. The independent
10,000-input E-State VSA output check matched the base digest with no errors.

The eighteenth full-fixture run in `paired-eighteenth.json` compares the base
against candidate commit f6496df2, wheel SHA-256
bfc84f006952902c14cfe4269269a8441fe518f4289e3e21348d3d67fe0a239f. All
outputs and parse outcomes matched. ChEMBL USRCAT achieved 7.370x (bootstrap
lower 95% bound 7.349x); the other five cases did not meet 7x. Median
whole-process peak RSS fell in all six. `paired-unrolled-usrcat-direct.json`
compares 30 pairs with candidate `173bfcc3`: USRCAT ratios were 1.039x and
1.014x on ChEMBL and NCI (lower bounds 1.034x and 1.007x).

`small-usrcat-individual-eighteenth.json` records ten paired processes per
small input. The 12 outputs matched; the minimum median speedup was 1.362x
and the minimum bootstrap lower bound was 1.333x. This does not cover every
small molecule. E-State code is unchanged from the preceding candidate.

Two later experiments were reverted. `rejected-quantum-factors.json` compares
30 pairs of `f6496df2` and `4ab222f2` (wheel SHA-256
444b273254d87ea446d254ac8a6878bcc5291b953f01f1c2f507f33fae25d478).
ChEMBL and NCI E-State VSA improved 1.012x and 1.007x, but E-State indices
were 0.993x and 0.985x; the change was reverted.
`rejected-paired-frontiers.json` compares 30 pairs of `f6496df2` and
`958b2fa4` (wheel SHA-256
b29bb6ccb40932c4575a9294b72cf3c9e8d5ade48a10bea0b3efc6d6ce2970db).
USRCAT ratios were 0.998x on ChEMBL and 1.001x on NCI; the added complexity
was reverted. Both comparisons checked matching outputs.

The nineteenth full-fixture run in `paired-nineteenth.json` compares the base
against candidate commit b59af3e2, wheel SHA-256
ed17e014ef52b0f47548e0b1afc6bde4f8206010d5d2aa3ca7e3630313150ab0. All
outputs and parse outcomes matched. ChEMBL USRCAT achieved 7.281x (bootstrap
lower 95% bound 7.230x); the other five cases did not meet 7x. Median
whole-process peak RSS rose 64 KiB for ChEMBL E-State VSA and fell in the
other five cases; noise has not been ruled out.
`paired-small-six-ring-direct.json` compares 30 pairs with `f6496df2`: VSA
ratios were 1.014x and 1.011x on ChEMBL and NCI (lower bounds 1.011x and
1.007x).

`small-vsa-individual-nineteenth.json` records ten paired processes per small
input. The 12 outputs matched, with minimum median speedup 1.263x and minimum
bootstrap lower bound 1.202x; it does not cover all small molecules. The
independent 10,000-input E-State VSA output check matched the base digest. The
new six-ring test compares the previous algorithm on the fixed corpora and
4,096 deterministically generated small graphs.

`rejected-python-zero-sharing.json` compares 30 pairs of `b59af3e2` and
`e639337a` (wheel SHA-256
14d71160071a04ba9e9a3068ce5013a08f833f6dc99d298740b88c3291bd0b8f).
Reusing the Python zero float within each USRCAT result produced ratios of
0.990x and 0.997x on ChEMBL and NCI, so it was reverted.

The twentieth full-fixture run in `paired-twentieth.json` compares the base
against candidate commit a0b0336e, wheel SHA-256
7eef3646dabbf0e962b5b68a646a86f6295a9e1832edd4dbfb6f35fac8ba8713. All
outputs and parse outcomes matched. ChEMBL USRCAT achieved 7.297x (bootstrap
lower 95% bound 7.259x); the other five cases did not meet 7x. Median
whole-process peak RSS rose 8 KiB and 16 KiB for ChEMBL E-State indices and
VSA respectively and fell in the other four; noise has not been ruled out.
`paired-fused-six-rings-direct.json` compares 30 pairs with `b59af3e2`: VSA
ratios were 1.003x and 1.009x on ChEMBL and NCI (lower bounds 1.001x and
1.006x).

`small-vsa-individual-twentieth.json` records ten paired processes per small
input. The 12 outputs matched, with minimum median speedup 1.294x and minimum
bootstrap lower bound 1.274x; it does not cover all small molecules. The
independent 10,000-input E-State VSA output check matched the base digest.
The fused-ring fast path was checked against the full verdict on applicable
fixed-corpus inputs and on applicable cases among 4,096 deterministic fused
ring structures with varied elements, charges, bond orders and substituents.

The twenty-first full-fixture run in `paired-twenty-first.json` compares the
base against candidate commit 01a60643, wheel SHA-256
c7b746819f97f239b611109a2c6c90a895d295c787d7e81a0e5ae516bcfc34b8. All
outputs and parse outcomes matched. ChEMBL USRCAT achieved 7.311x (bootstrap
lower 95% bound 7.291x); the other five cases did not meet 7x. Median
whole-process peak RSS rose 80 KiB for ChEMBL E-State VSA and fell in the
other five cases; noise has not been ruled out.

`paired-deferred-parity-direct.json` records 30 alternating first-call pairs
against `a0b0336e`: ChEMBL VSA was 0.987x (lower 0.984x), while NCI was
1.136x (lower 1.132x). Median peak RSS was unchanged on ChEMBL and 136 KiB
higher on NCI in this direct comparison; the full comparison against the base
still showed NCI RSS 8,440 KiB lower. `paired-deferred-parity-warm.json`
records 30 pairs after one VSA warm-up call per molecule: ChEMBL was 0.991x
(lower 0.979x), NCI 1.033x (lower 1.022x). Reproduce warmed comparisons
with `bench_estate_usrcat_full_paired.py --warm --operation estate_vsa`.

`small-vsa-individual-twenty-first.json` records ten paired processes per
small input. The 12 outputs matched, with minimum median speedup 1.280x and
minimum bootstrap lower bound 1.258x; it does not cover every small molecule.
The independent 10,000-input E-State VSA check matched the base digest.
`check_descriptor_after_vsa.py` also compares the first 1,000 records from
each fixture after VSA has populated caches, covering Labute ASA, RDKit TPSA,
LogP, SlogP VSA, PEOE VSA and SMILES; both wheels produced digest
`be9205401ac450591b93596a825e556ddf1fce8e5b9687a35aa5628bf87333c7`.
Rust tests additionally check concurrent cold access, mutation invalidation,
fixed-corpus bond-order equivalence and applicable deterministic small graphs.

The twenty-second full-fixture run in `paired-twenty-second.json` compares the
base against candidate commit eaccd205, wheel SHA-256
39f33dc4bbcf678e13d0455f1b0ef277f1c8de9ada64d398fc84116c6ebe5531. All
outputs and parse outcomes matched. ChEMBL USRCAT achieved 7.305x (bootstrap
lower 95% bound 7.278x); the other five cases did not meet 7x. Median
whole-process peak RSS rose 8 KiB for ChEMBL E-State VSA and fell in the
other five cases. In a separate 60-pair repeat (`paired-identity-memory-repeat.json`),
median RSS was 8 KiB lower for ChEMBL VSA and 8,480 KiB lower for NCI VSA.
These small ChEMBL differences do not establish whether memory increased.

`paired-identity-cache-vs-previous.json` compares 30 first-call pairs against
`a0b0336e`: VSA ratios were 0.984x on ChEMBL and 1.127x on NCI (lower bounds
0.969x and 1.114x). `paired-identity-cache-warm.json` records 30 pairs after
one VSA warm-up: ChEMBL was 1.002x (lower 0.993x), NCI 1.031x (lower 0.983x).
`paired-identity-cache-direct.json` compares 30 first-call pairs against the
compact-cache candidate `6a336cf1`: VSA ratios were 0.988x on ChEMBL and
0.983x on NCI, while median RSS was 80 KiB lower on ChEMBL and 24 KiB higher
on NCI. The full comparison against base showed NCI RSS 8,528 KiB lower.
`paired-atomic-cache-direct.json` compares the compact-cache candidate with
`01a60643`; the preceding 60-pair repeat for that version is in
`paired-deferred-memory-repeat.json`.

`small-vsa-individual-twenty-second.json` records ten pairs per small input.
The 12 outputs matched, with minimum median speedup 1.274x and minimum lower
bound 1.251x; other small molecules remain untested. The independent
10,000-input E-State VSA output check and the 2,000-input post-VSA descriptor
check both matched the base digests recorded above.

A polycyclic USRCAT experiment pruned pendant trees and computed weighted
shortest paths on the remaining core, falling back for unsupported graphs.
The existing USRCAT corpus and boundary differential tests passed, but 15
alternating full-corpus pairs against `eaccd205` gave median ratios of 0.823x
on ChEMBL and 0.932x on NCI (lower bounds 0.812x and 0.918x). The change
was reverted; raw measurements are in `rejected-polycyclic-pruning.json`.

Two further exploratory native comparisons used 12 alternating pairs of the
release `estate_perf_probe`, each pair timing three fresh batches per corpus.
USRCAT tree/unicyclic workspace specialization gave 0.996x on ChEMBL and
0.994x on NCI; the raw ratios are in `rejected-small-tree-native.json`.
Specializing Labute per-atom output to omit the unused molecular summary gave
1.010x and 0.999x for E-State VSA; see `rejected-labute-summary-native.json`.
These exploratory runs compared checksums, not individual bitwise values, and
did not establish a useful cross-corpus gain. Both changes were reverted.

Excluding equal-intrinsic atoms from E-State BFS targets preserved all
existing reference corpus and boundary tests. A 12-pair native preliminary
comparison, with three fresh batches per pair, gave ratios 0.780x and 0.846x
on ChEMBL and NCI (`rejected-estate-targets-native.json`); the extra grouping
work outweighed traversal savings and the change was reverted.

A sliding-window weighted cycle-distance sum reduced the unicyclic part of
USRCAT from quadratic to linear in ring size. It matched the original distance
matrix for ring sizes 3 through 64 with varied attached leaves and passed the
existing corpus regressions. Twelve native preliminary pairs indicated 1.009x
and 1.014x for ChEMBL and NCI, but 30 alternating Python first-call pairs
against `eaccd205` gave 0.997x and 0.978x (lower bounds 0.994x and 0.967x).
The experiment was reverted. Python measurements are in
`rejected-linear-ring.json`; the experimental wheel was built from `58518171`
and its SHA-256 is `164b83864dd08c05644c36592e8f664c40b40589438c9e6a071d3a8a115ece9c`.

A native sampling run with parsing excluded identified bit-counting in the
small USRCAT graph traversal as a hot operation. Moving bit counting into a
separate slice reduction gave preliminary 12-pair native ratios of 1.005x
for ChEMBL and 0.988x for NCI (`rejected-popcount-pass-native.json`). This
experiment was reverted without a Python wheel.

Two safe packed-popcount variants stored two <=32-bit rows in one word.
Twelve native pairs gave 0.967x / 0.985x when counting inside the traversal
and 0.934x / 0.957x for a separate packed-count pass (ChEMBL / NCI). Both
were reverted; see `rejected-packed-pop-native.json` and
`rejected-packed-pop-pass-native.json`.

The twenty-third run compares the base wheel with `c539bb34`, whose wheel
SHA-256 is `3fd5a7d1ec0c84a32b5d74a41c681181c2fbd2b8f7b189669bcd40e5ddcc2893`.
Twenty alternating fresh-process pairs gave ChEMBL speedups of 5.166x, 3.342x,
and 7.509x, and NCI speedups of 4.670x, 3.282x, and 5.777x, respectively,
for E-State indices, E-State VSA and USRCAT. The lower 95% bounds were 5.142x,
3.330x, 7.454x and 4.640x, 3.272x, 5.754x. Output hashes and parse outcomes
matched. Median peak RSS changes were -64, 0, -1,344 KiB for ChEMBL and -128,
-8,496, -704 KiB for NCI. These whole-process measurements fluctuate, so they
do not prove memory is never increased. See `paired-twenty-third.json`.

The 32-bit rows in the USRCAT traversal were compared directly with
`eaccd205` in 30 fresh-process pairs: ChEMBL 1.023x (lower bound 1.018x), NCI
1.016x (lower bound 1.012x); see `paired-compact-usrcat-direct.json`.
For the 12 individual small inputs, ten paired measurements against the base
had a minimum median speedup of 1.378x and a minimum lower bound of 1.361x;
results and hashes are in `small-usrcat-individual-twenty-third.json`.
These inputs do not establish the result for every small molecule.

A further 16-bit specialization for graphs of at most 16 atoms did not
improve on `c539bb34`: twelve preliminary native pairs gave 0.993x on
ChEMBL and 0.987x on NCI. The code was reverted; the raw ratios are in
`rejected-u16-native.json`.

An E-State sampling run with parsing excluded identified distance traversal
and layer assignment as hot. A separate 32-bit bitset path for at most 32
atoms gave preliminary native ratios 0.995x and 0.988x on ChEMBL and NCI
against `c539bb34`. It was reverted; see `rejected-estate-u32-native.json`.

An eight-atom lookup-table expansion for E-State BFS distance layers was
slower despite reducing per-atom stores: preliminary 12-pair native ratios
were 0.949x on ChEMBL and 0.968x on NCI against `c539bb34`. The code was
reverted; see `rejected-estate-layer-bytes-native.json`.

Storing squared BFS distances as u16 values computed once per layer avoided
repeated denominator multiplication, but native preliminary ratios were
0.998x and 0.995x on ChEMBL and NCI against `c539bb34`. The code was
reverted; see `rejected-estate-denominator-native.json`.

Reusing the 64-byte distance array between roots, with explicit clearing of
unreachable targets, passed the E-State reference and boundary tests but
showed preliminary native ratios of 1.004x and 0.998x on ChEMBL and NCI.
The change was reverted; see `rejected-estate-dists-reuse-native.json`.

The USRCAT outputs of `c539bb34` also matched the baseline bit for bit on
all 10,000 RDKit.js corpus inputs. Both wheels parsed all records with no
errors and produced digest
`dbd34ff217c9f0c8203fac3a40396e3124d8ddab609fea314e2a6b4572341650`.
Run `scripts/benchmarks/check_usrcat_10k.py` with each extracted wheel on
`PYTHONPATH` from the repository root to reproduce this check.

The same baseline-versus-`c539bb34` 10,000-input comparison also matched
for E-State indices (digest
`ff964f7356cb6cae3275ed62d56f8217ace225700dd72f81c66f17e4f269ccf2`) and
E-State VSA (digest
`e6d1d4fe10a369105e4aaaed4bdf1a8ed210824dc3465758acc7878e0881e2bf`).
Both wheels parsed all records with no errors. The reproducible workers are
`check_estate_indices_10k.py` and `check_estate_vsa_10k.py`.

The twenty-fourth run compares the base wheel with `2e10929f`, whose wheel
SHA-256 is `d237cbf98540be58808d6504704c857d5b8abf01a3b42b2942cd4f0db1f6ca62`.
Twenty alternating fresh-process pairs gave ChEMBL speedups of 5.594x, 3.510x,
and 7.367x, and NCI speedups of 4.802x, 3.340x, and 5.578x, respectively,
for E-State indices, E-State VSA and USRCAT. Lower 95% bounds were 5.527x,
3.483x, 7.302x and 4.763x, 3.320x, 5.509x. All full-fixture hashes and parse
outcomes matched. Median peak RSS changes were -160, +8 and -1,368 KiB for
ChEMBL and -248, -8,536 and -784 KiB for NCI. A 60-pair VSA repeat gave -16
and -8,552 KiB on ChEMBL and NCI. These fluctuations do not prove the memory
condition is met; see `paired-twenty-fourth.json` and
`paired-simd-vsa-memory-repeat.json`.

Thirty direct pairs against `c539bb34` found E-State index ratios of 1.074x /
1.049x (lower bounds 1.070x / 1.038x) and VSA ratios of 1.037x / 1.019x
(lower bounds 1.025x / 1.017x), on ChEMBL / NCI. USRCAT ratios were 0.989x /
0.987x (lower bounds 0.982x / 0.977x), even though its source was unchanged.
See the three `paired-simd-*-direct.json` files. Ten pairs for each of 16 small
inputs found minimum median ratios of 1.589x and 1.274x for indices and VSA,
with minimum lower bounds of 1.528x and 1.208x. The four additional inputs
exercise fused rings. Individual data are in `small-*-individual-twenty-fourth.json`; the paired
runner is `scripts/benchmarks/bench_estate_usrcat_small_paired.py`.

All three APIs from `2e10929f` matched the baseline bit for bit on all 10,000
RDKit.js corpus inputs, with the same digests as the previous validation and
no parse errors. Focused Rust reference tests include fused, disconnected,
explicit-hydrogen, self-bond and 31/32/33-atom boundary graphs; clippy and the
wasm32 compile check passed. This remains an intermediate result: five of the
six lower bounds are below the required 7x.

Two variants skipped the upper 16 SIMD lanes for inputs of 16 atoms or fewer.
The per-row conditional gave preliminary native ratios of 0.993x / 0.980x,
and moving the conditional outside the loops gave 0.996x / 0.987x, on
ChEMBL / NCI. Both were reverted; see `rejected-floyd-upper-native.json`
and `rejected-floyd-unswitch-native.json`.

The twenty-fifth run compares the base wheel with `e428c484`, whose wheel
SHA-256 is `7dedbb9b6bc0685c216a495d5f6ef9e72a058890c200efeb16ea9e15184e825b`.
Twenty alternating fresh-process pairs gave ChEMBL speedups of 5.690x, 3.538x,
and 7.280x, and NCI speedups of 4.935x, 3.367x, and 5.721x, respectively,
for E-State indices, E-State VSA and USRCAT. Lower 95% bounds were 5.673x,
3.517x, 7.225x and 4.828x, 3.296x, 5.611x. All full-fixture output hashes and
parse outcomes matched. Median peak RSS changes were -88, -56 and -1,376 KiB
for ChEMBL and -112, -8,544 and -736 KiB for NCI. These whole-process values
fluctuate and do not prove that memory never increases. See
`paired-twenty-fifth.json`.

Thirty direct pairs against `2e10929f` found index ratios 1.039x / 1.005x
(lower bounds 1.030x / 0.991x), VSA ratios 1.027x / 0.996x (lower bounds
1.015x / 0.990x), and USRCAT ratios 1.009x / 1.005x (lower bounds 1.002x /
0.997x), on ChEMBL / NCI. Median peak RSS changes relative to that candidate
were +64 / +56 KiB for indices and -48 / -24 KiB for VSA. The NCI direct
speed differences and the memory differences remain uncertain. See the three
`paired-simd48-*-direct.json` files.

Ten pairs for each of 16 small inputs found minimum median ratios of 1.489x
and 1.298x for indices and VSA, with minimum lower bounds of 1.383x and 1.238x;
see `small-*-individual-twenty-fifth.json`. All three APIs matched the base
bit for bit on the separate 10,000-input RDKit.js corpus with the previously
recorded digests and no parse errors. Rust reference, boundary and self-bond
tests, clippy, and the wasm32 compile check passed. Five of six 7x lower-bound
requirements remain unmet.

Extending the vectorized distance matrix through 64 atoms showed no clear
benefit in 12 preliminary native pairs: 1.002x / 1.003x on ChEMBL / NCI
against `e428c484`. The additional matrix increases stack use, so this
variant was reverted; see `rejected-floyd64-native.json`.

Reading E-State distance rows in place instead of copying and normalizing
them gave preliminary native ratios of 0.979x / 0.996x on ChEMBL / NCI.
The change was reverted; see `rejected-floyd-nocopy-native.json`.

Sharing the two matrix-accumulation implementations was compared against
`e428c484` in 30 alternating Python pairs. E-State index ratios were 1.000x /
0.994x, VSA ratios 1.006x / 0.992x, and USRCAT ratios 0.987x / 0.996x on
ChEMBL / NCI. The ChEMBL USRCAT lower bound was 0.983x. Although USRCAT source
was unchanged, this wheel showed a measurable regression, so the refactoring
was reverted; see `rejected-matrix-helper-direct.json`. The trial wheel was
built from `998a473e` (SHA-256
`932777cbeb5f1d89709f284a320ce58407ed1f14fc05438e8ea882ec6403037c`).

Replacing the heap intrinsic-state buffer with a fixed 64-element stack
buffer gave preliminary 30-pair native ratios of 1.003x / 1.005x on ChEMBL /
NCI, with substantial run-to-run variation. The change was reverted; see
`rejected-estate-fixed-stack-native.json`.

A bit-parallel simultaneous BFS for all source atoms, restricted to 32
atoms, was slower than the SIMD distance matrix. Thirty preliminary native
pairs gave 0.719x / 0.718x on ChEMBL / NCI. The code was reverted; see
`rejected-estate-parallel-bfs-native.json`.

Skipping the Floyd-Warshall diagonal row update gave 0.947x / 0.961x on
ChEMBL / NCI in 30 preliminary native pairs. The extra condition cost more
than the avoided work and the change was reverted; see
`rejected-floyd-diagonal-native.json`.

The twenty-sixth run compares the base wheel with `ca3f3feb`, whose wheel
SHA-256 is `ec833c7846e686ea9e5b4e027550e077653ac407521015bdc34589712cda5095`.
Twenty alternating fresh-process pairs gave ChEMBL speedups of 6.735x, 3.897x,
and 7.449x, and NCI speedups of 5.511x, 3.496x, and 5.797x, respectively,
for E-State indices, E-State VSA and USRCAT. Lower 95% bounds were 6.699x,
3.885x, 7.417x and 5.475x, 3.467x, 5.776x. All fixture output hashes and
parse outcomes matched. Median peak RSS changes were -144, -32 and -1,392 KiB
for ChEMBL and -176, -8,528 and -760 KiB for NCI. Whole-process memory
measurements fluctuate, so the no-increase condition remains unproven. See
`paired-twenty-sixth.json`.

Thirty direct pairs against `e428c484` gave index ratios of 1.161x / 1.085x
(lower bounds 1.159x / 1.083x), VSA ratios of 1.093x / 1.039x (lower bounds
1.089x / 1.034x) and USRCAT ratios of 0.991x / 0.998x (lower bounds 0.987x /
0.984x) on ChEMBL / NCI. The USRCAT confidence intervals include 1.0; see
`paired-branchless-direct.json`.

For 16 small inputs, ten pairs apiece found minimum median speedups of 1.495x,
1.282x and 1.008x for indices, VSA and USRCAT, with minimum lower bounds of
1.474x, 1.242x and 0.994x. The uncertain USRCAT result was an explicit-H
fused ring: a separate 60-pair repeat gave 1.018x with lower bound 1.014x.
See `small-*-individual-twenty-sixth.json` and
`small-usrcat-explicit-h-repeat.json`. These inputs do not cover all small
molecules.

All three APIs matched the base bit for bit on all 10,000 RDKit.js corpus
inputs, with the previously recorded digests and no parse errors. Rust
reference, boundary, disconnected and self-bond tests, clippy and the wasm32
compile check passed. Five of six 7x lower-bound requirements remain unmet.

The twenty-seventh run compares the base wheel with `2af64de8`, whose wheel
SHA-256 is `16824846adaa646113a02209caf1aae073805e9e766621f3ab575142f89667af`.
Twenty alternating fresh-process pairs gave ChEMBL speedups of 6.805x, 3.912x,
and 7.479x, and NCI speedups of 5.607x, 3.480x, and 5.793x for E-State
indices, E-State VSA and USRCAT. Lower 95% bounds were 6.775x, 3.905x,
7.438x and 5.580x, 3.455x, 5.717x. All fixture output hashes and parse
outcomes matched. Median peak RSS changes were -144, -48 and -1,304 KiB for
ChEMBL and -184, -8,536 and -720 KiB for NCI. Whole-process memory
measurements fluctuate, so the no-increase condition remains unproven. See
`paired-twenty-seventh.json`.

Thirty direct pairs against `ca3f3feb` gave index ratios 1.023x / 1.008x
(lower bounds 1.016x / 1.007x), VSA ratios 1.006x / 0.996x (lower bounds
1.003x / 0.991x), and USRCAT ratios 0.997x / 1.006x (lower bounds 0.993x /
0.990x) on ChEMBL / NCI. NCI VSA and both USRCAT confidence intervals include
1.0. Direct median RSS changes varied from -48 to +48 KiB; see
`paired-branchless64-direct.json`.

Ten pairs for 16 small inputs found minimum median ratios 1.544x, 1.183x and
1.007x for indices, VSA and USRCAT, with minimum lower bounds 1.501x, 1.160x
and 0.997x. For the uncertain explicit-H USRCAT case, a separate 60-pair repeat
found 1.010x with a lower bound of 1.0007x. These cases do not cover every
small molecule. See `small-*-individual-twenty-seventh.json` and
`small-usrcat-explicit-h-repeat-64.json`.

All three APIs matched the base bit for bit on all 10,000 RDKit.js corpus
inputs, with previously recorded digests and no parse errors. Rust reference,
boundary (including 63/64/65 atoms), disconnected and self-bond tests, clippy
and wasm32 compile checks passed. Five of six 7x lower bounds remain unmet.

The twenty-eighth run compares the base wheel with `a328fcff`, whose wheel
SHA-256 is `a92f7540cf0cff8d9202d45353ebf250acfccfa5d20f733eebec77fb137d391b`.
Twenty alternating fresh-process pairs gave ChEMBL speedups of 6.766x, 3.978x,
and 7.457x, and NCI speedups of 5.670x, 3.497x, and 5.696x for E-State
indices, E-State VSA and USRCAT. Lower 95% bounds were 6.723x, 3.937x,
7.423x and 5.616x, 3.407x, 5.649x. All fixture output hashes and parse
outcomes matched. Median peak RSS changes were -56, -88 and -1,296 KiB for
ChEMBL and -176, -8,512 and -704 KiB for NCI. The no-increase memory
condition remains unproven because whole-process measurements fluctuate; see
`paired-twenty-eighth.json`.

Thirty direct pairs against `2af64de8` found index ratios of 1.004x / 1.014x
(lower bounds 0.999x / 1.007x), VSA ratios 0.997x / 1.020x (lower bounds
0.993x / 1.011x), and USRCAT ratios 0.997x / 0.999x (lower bounds 0.977x /
0.991x) on ChEMBL / NCI. Confidence intervals include 1 for the ChEMBL index
and VSA comparisons and both USRCAT comparisons. The full data are in
`paired-small-graph-routing-direct.json`.

Ten pairs for each of 16 small inputs found minimum median ratios 1.733x,
1.309x and 1.032x for indices, VSA and USRCAT; their minimum lower bounds
were 1.660x, 1.245x and 0.994x. The uncertain explicit-H USRCAT input was
repeated for 60 pairs, yielding 1.011x with a 1.004x lower bound. These cases
do not cover every small molecule. See `small-*-individual-twenty-eighth.json`
and `small-usrcat-explicit-h-repeat-routing.json`.

All three APIs matched the base bit for bit on all 10,000 RDKit.js corpus
inputs, with previously recorded digests and no parse errors. Rust reference,
15/16/17-atom and other boundary, disconnected and self-bond tests, clippy
and the wasm32 compile check passed. Five of six 7x lower bounds remain unmet.

Routing all trees and single rings through the matrix path gave preliminary
native ratios of 0.993x / 1.026x on ChEMBL / NCI. Restricting that change
to at most 24 atoms gave 0.998x / 1.006x against the accepted 16-atom routing.
Both variants were reverted; see `rejected-estate-no-tree-native.json` and
`rejected-tree24-native.json`.

The twenty-ninth run compares the base wheel with `fc92f5d1`, whose wheel
SHA-256 is `1c19cbf23715d5ff20dbbf5eb10c97b2755aa8f458db88b989a0f2cb097230f5`.
Twenty alternating fresh-process pairs gave ChEMBL speedups of 7.462x, 4.122x,
and 7.377x, and NCI speedups of 5.791x, 3.605x, and 5.570x for E-State
indices, E-State VSA and USRCAT. Lower 95% bounds were 7.393x, 4.099x,
7.324x and 5.734x, 3.581x, 5.547x. All fixture output hashes and parse
outcomes matched. Median peak RSS changes were -32, -24 and -1,296 KiB for
ChEMBL and -120, -8,488 and -664 KiB for NCI. Whole-process memory
measurements fluctuate; the no-increase condition remains unproven. See
`paired-twenty-ninth.json`.

Thirty direct pairs against `a328fcff` gave index ratios 1.108x / 1.020x
(lower bounds 1.101x / 1.016x), VSA ratios 1.054x / 1.021x (lower bounds
1.050x / 1.018x), and USRCAT ratios 0.989x / 0.970x (lower bounds 0.984x /
0.967x) on ChEMBL / NCI. The USRCAT source was unchanged; a 60-pair repeat
found ratios 0.993x / 0.965x. This is a material measured tradeoff, not
attributed to a proven cause. See `paired-local-accum-direct.json` and
`paired-local-accum-usrcat-repeat.json`.

Ten pairs for 16 small inputs found minimum median ratios 1.636x, 1.298x and
0.991x for indices, VSA and USRCAT, with minimum lower bounds 1.601x, 1.283x
and 0.985x. For the uncertain explicit-H USRCAT input, a 60-pair repeat gave
1.006x with a 1.0008x lower bound. The conflicting runs and limited sample
leave the no-small-input-regression condition unproven. See
`small-*-individual-twenty-ninth.json` and
`small-usrcat-explicit-h-repeat-accum.json`.

All three APIs matched the base bit for bit on all 10,000 RDKit.js corpus
inputs, with previously recorded digests and no parse errors. Rust reference,
boundary, disconnected and self-bond tests, clippy and wasm32 compile checks
passed. Four of six 7x lower bounds remain unmet.

Preventing inlining of the Rust USRCAT function (`3898b11f`, wheel SHA-256
`2e93137e8ecf7e87314b2b594b3fb3744798c2a8e8181e40930ff82f3b65468d`)
restored the NCI USRCAT direct ratio by 1.036x (lower bound 1.033x) against
`fc92f5d1`, while the other APIs had small or uncertain differences. However,
ChEMBL VSA whole-process peak RSS was 64 KiB higher than the base in both
20- and 60-pair median measurements, and the explicit-H small USRCAT case's
60-pair lower bound was 0.997x. Given the memory and small-input criteria,
the attribute was reverted. Raw data are in
`rejected-usrcat-noinline-{direct,full,memory-repeat,small-repeat}.json`.

The thirtieth run compares the base wheel with `b9822f52`, whose wheel
SHA-256 is `ede4a68f7fe75637f4bba0bb87184f263639812ec76339958cfda32f40731cca`.
Twenty alternating fresh-process pairs gave ChEMBL speedups of 7.511x, 4.096x,
and 7.414x, and NCI speedups of 5.983x, 3.589x, and 5.677x for E-State
indices, E-State VSA and USRCAT. Lower 95% bounds were 7.277x, 4.046x,
7.277x and 5.919x, 3.473x, 5.517x. All fixture output hashes and parse
outcomes matched. Median peak RSS changes were -136, 0 and -1,408 KiB for
ChEMBL and -216, -8,560 and -736 KiB for NCI. A separate 60-pair VSA repeat
showed -16 / -8,536 KiB. Whole-process memory measurements fluctuate, so the
no-increase condition remains unproven; see `paired-thirtieth.json` and
`paired-explicit-h-memory-repeat.json`.

With the USRCAT function inlined in Rust but the Python method kept separate,
30 direct pairs (`2aff3d75` versus `fc92f5d1`) gave USRCAT ratios 1.010x /
1.033x (lower bounds 1.004x / 1.024x) on ChEMBL / NCI, restoring the NCI
performance lost after the E-State accumulation change. That intermediate
wheel's 60-pair ChEMBL VSA RSS median was still 32 KiB above base; see
`paired-py-noinline-direct.json` and `paired-py-noinline-memory-repeat.json`.
A later 30-pair direct USRCAT comparison of `b9822f52` with `a328fcff`
(the version before the E-State accumulation change) gave 0.997x / 1.002x
(lower bounds 0.995x / 0.998x; both confidence intervals include 1). The
subsequent explicit-H change's comparisons with `2aff3d75` are in
`paired-explicit-h-direct.json` and `paired-explicit-h-vs-pre-accum.json`.

Ten pairs for each of 16 small inputs found minimum median ratios 1.641x,
1.313x and 1.341x for indices, VSA and USRCAT, with minimum lower bounds
1.600x, 1.235x and 1.303x. The previously uncertain explicit-H fused ring's
USRCAT ratio was 3.660x. These cases do not cover all small molecules. See
`small-*-individual-thirtieth.json`. The full explicit-H graph semantics,
including disconnected heavy atoms, H as an intermediate, isotopes and
64/65-atom boundary inputs, match the original USRCAT implementation.

All three APIs matched the base bit for bit on all 10,000 RDKit.js corpus
inputs, with previously recorded digests and no parse errors. Focused Rust
reference tests, clippy and the wasm32 compile check passed. Four of six 7x
lower bounds remain unmet.

Reusing the same explicit-valence sum across two aromaticity candidate checks
gave preliminary native VSA ratios of 0.996x / 1.007x on ChEMBL / NCI;
a second 30-pair run gave 0.995x / 1.005x. The change was reverted because
the ChEMBL result was consistently slower and the NCI gain was small. See
`rejected-shared-valence-native.json`.

Three experimental VSA routes attempted to obtain descriptor bond orders
directly from the RDKit-compatible model. Retaining parity computation gave
preliminary native ratios 1.016x / 1.002x; dropping it without sufficient
safety guards gave 1.032x / 1.057x. A guarded version, limited to the standard
hook and a fully modeled graph with an observable correction, gave 0.981x /
1.023x on ChEMBL / NCI. All experimental code was reverted: the speed benefit
was limited or uncertain after guarding, and custom hooks and exceptional
parity failures must retain their existing behavior. Raw ratios are in
`rejected-direct-model-native.json`, `rejected-direct-model-noparity-native.json`
and `rejected-guarded-model-native.json`.

A further guarded model trial cached its bond orders in the existing parity
memo. Thirty paired Python measurements against `b9822f52` gave first-call
VSA ratios of 1.004x / 1.031x on ChEMBL / NCI (lower bounds 0.996x /
1.027x). With one untimed call before measurement, the ratios were 1.014x /
0.978x (lower bounds 1.009x / 0.972x). All fixture hashes matched, and
additional corpus, generated-metal, custom-hook and concurrent-call tests
passed. The NCI warmed regression and the limited first-call gain did not
justify the extra cache API and complexity, so this trial was reverted. See
`rejected-cached-model-direct.json` and `rejected-cached-model-warm.json`.

The thirty-first run compares the base wheel with `bb9c2074`, whose wheel
SHA-256 is `721f07fc83b2af74534e5b11cf1e83ffc624e24a0ff70becba61207076f2a8b4`.
For molecules with at most 16 atoms it uses a 16-by-16 distance matrix, while
preserving the pair accumulation order. Twenty alternating fresh-process
pairs gave ChEMBL speedups of 7.511x, 4.077x and 7.374x and NCI speedups of
6.009x, 3.562x and 5.634x for E-State indices, E-State VSA and USRCAT.
The respective lower 95% bounds were 7.489x, 4.064x, 7.339x and 5.973x,
3.548x, 5.574x. All fixture output hashes and parse outcomes matched. Median
peak RSS changes were -160, -32 and -1,424 KiB for ChEMBL and -280, -8,512
and -808 KiB for NCI. Whole-process measurements fluctuate and do not prove
the no-increase requirement; see `paired-thirty-first.json`.

Thirty direct pairs against `b9822f52` gave index ratios 1.036x / 1.039x,
VSA ratios 1.008x / 0.999x and USRCAT ratios 1.000x / 1.008x on ChEMBL /
NCI; the respective lower bounds were 1.027x / 1.035x, 1.002x / 0.995x
and 0.997x / 1.005x. See `paired-matrix16-direct.json`.

Ten pairs for each of 16 small inputs gave minimum median ratios 1.710x,
1.317x and 1.370x, with minimum lower bounds 1.660x, 1.251x and 1.345x.
These samples do not prove the condition for every small input. All three
APIs matched the base bit for bit on the independent 10,000-input RDKit.js
corpus, with the previously recorded digests. Rust original-reference and
boundary tests, clippy and the wasm32 compile check passed. Four of six 7x
lower bounds remain unmet.

Replacing the small-graph USRCAT bitset traversal with a SIMD distance matrix
gave preliminary native ratios 1.022x / 1.028x on ChEMBL / NCI, but Python
30-pair ratios against `bb9c2074` were 0.989x / 1.004x (lower bounds 0.984x /
0.996x). A 60-pair repeat gave 0.995x / 1.007x (lower bounds 0.992x /
1.000x). Corpus, disconnected-graph and boundary tests passed, but the trial
was reverted due to the ChEMBL regression and uncertain NCI gain. See
`rejected-usrcat-simd-direct.json` and `rejected-usrcat-simd-repeat.json`.

Unrolling the 32-atom E-State distance-matrix row updates in pairs gave
preliminary native index ratios 1.013x / 1.012x on ChEMBL / NCI, with a
repeat of 1.008x / 1.006x. Python 30-pair index ratios against `bb9c2074`
were 1.004x / 0.973x (lower bounds 0.998x / 0.965x); a 60-pair repeat gave
0.994x / 0.945x (lower bounds 0.985x / 0.925x). USRCAT also varied: 0.993x /
0.975x in the first run and 1.001x / 0.988x in the repeat. The exact cause
of these differences was not established. The trial was reverted. See
`rejected-unroll-rows-direct.json`, `rejected-unroll-rows-indices-repeat.json`
and `rejected-unroll-rows-usrcat-repeat.json`.

A preliminary Labute trial replaced bond overlap divisions for nine common
elements with a precomputed table. Thirty native pairs gave VSA ratios 0.984x /
0.996x on ChEMBL / NCI; this checksum-only experiment was reverted. Raw ratios
are in `rejected-labute-overlap-table-native.json`.

The thirty-second run compares the base wheel with `755f223b`, whose wheel
SHA-256 is `baf225609b35f11028842971002ecfc14d9e0d02fca0d6287fef139495c6ad9f`.
It uses a small table for common intrinsic values; an exhaustive test checks
all 648 entries bit for bit against the original calculation. Twenty paired
fresh processes gave ChEMBL speedups of 7.691x, 4.149x and 7.558x and NCI
speedups of 6.192x, 3.563x and 5.788x for indices, VSA and USRCAT. Lower
95% bounds were 7.640x, 4.124x, 7.548x and 6.176x, 3.551x, 5.770x. Fixture
outputs and parse outcomes matched. Median peak RSS changes were -120, +40
and -1,456 KiB for ChEMBL and -176, -8,512 and -776 KiB for NCI. A 60-pair
VSA repeat showed -16 / -8,496 KiB. These conflicting ChEMBL RSS results
leave the no-increase condition unproven; see `paired-thirty-second.json`
and `paired-intrinsic-table-memory-repeat.json`.

Thirty direct pairs versus `bb9c2074` gave index ratios 1.018x / 1.017x,
VSA ratios 1.006x / 1.003x and USRCAT ratios 1.006x / 1.012x on ChEMBL /
NCI; lower bounds were 1.014x / 1.010x, 0.997x / 1.000x and 1.000x / 1.003x.
Ten pairs for each of 16 small inputs gave minimum median ratios 1.715x,
1.261x and 1.370x with lower bounds 1.673x, 1.244x and 1.349x. All three
APIs matched the base bit for bit on the 10,000-input RDKit.js corpus.
Original-reference, boundary, clippy and wasm32 checks passed. The sample does
not prove non-regression for all small inputs; four 7x bounds remain unmet.

Gathering the nitrogen and oxygen hydrogen-count inputs while building the
USRCAT adjacency masks gave native ratios 1.020x / 1.021x, repeated at
1.020x / 1.023x on ChEMBL / NCI. Python 30-pair ratios against `755f223b`
were 0.989x / 0.997x (lower bounds 0.984x / 0.993x); a 60-pair repeat gave
0.994x / 1.003x (lower bounds 0.991x / 0.997x). Corpus and reference tests
passed, but the trial was reverted because Python showed a ChEMBL regression
and an uncertain NCI difference. See `rejected-fused-usrcat-hcount-direct.json`
and `rejected-fused-usrcat-hcount-repeat.json`.

Expanding the intrinsic table to elements 3..=18 gave native index ratios
1.004x / 1.007x, repeated at 1.005x / 1.007x on ChEMBL / NCI. Replacing it
with eight common elements gave 0.993x / 0.995x. These checksum-only trials
were reverted because the first variant doubled table size for a small gain
and the second was slower. See `rejected-extended-intrinsic-table-native.json`.

Precomputing the 36 USRCAT scale constants gave native ratios 1.001x / 1.009x,
repeated at 1.002x / 1.012x on ChEMBL / NCI. Python 30-pair ratios against
`755f223b` were 1.004x / 0.988x (lower bounds 0.999x / 0.983x); a 60-pair
repeat gave 0.997x / 0.999x (lower bounds 0.993x / 0.995x). Reference tests
passed, but the trial was reverted because a Python speedup was not established.
See `rejected-usrcat-scales-direct.json` and `rejected-usrcat-scales-repeat.json`.

A bounded fused-six-carbon-ring descriptor shortcut agreed with the complete
aromaticity verdict for 151 eligible molecules from the two fixtures. Native
VSA ratios were 0.999x / 1.006x, repeated at 1.001x / 1.007x on ChEMBL / NCI.
The trial was reverted because its narrow applicability and small measured gain
did not justify the additional aromaticity logic. Raw checksum-only pairs are
in `rejected-fused-six-carbon-native.json`.

Constructing the E-State heavy-atom mask in one operation for molecules with
no explicit hydrogen gave native index ratios 1.016x / 1.013x, repeated at
1.012x / 1.014x on ChEMBL / NCI. Python 30-pair index ratios against
`755f223b` were 1.009x / 1.000x, while USRCAT ratios were 1.003x / 0.994x.
A 60-pair USRCAT repeat gave 1.001x / 0.993x (lower bounds 0.997x / 0.988x).
The change was reverted due to the repeated NCI USRCAT regression; its cause
is unproven. See `rejected-heavy-mask-direct.json` and
`rejected-heavy-mask-usrcat-repeat.json`.

Computing the two Labute bond-overlap contributions with an f64x2 SIMD vector
gave native VSA ratios 1.004x / 1.000x, repeated at 1.000x / 0.999x on
ChEMBL / NCI. This checksum-only trial was reverted because it showed no
meaningful gain; see `rejected-simd-labute-overlap-native.json`.

The thirty-third run compares base with `131cb994`, whose wheel SHA-256 is
`5faeea67db382801a0bdcd7fa01845347f5e829e492ea35ba51e24b9b541d5a7`.
Using matrix distances for graphs of 17–24 atoms with exactly as many bonds as
atoms gave 20-pair ChEMBL speedups 7.790x, 4.148x and 7.553x and NCI
speedups 6.265x, 3.591x and 5.832x for indices, VSA and USRCAT. Lower 95%
bounds were 7.763x, 4.129x, 7.509x and 6.211x, 3.576x, 5.801x. Fixture
outputs and parse outcomes matched. Median process peak RSS changes were
-152, -24 and -1,464 KiB on ChEMBL and -128, -8,504 and -784 KiB on NCI.
Previous whole-process results fluctuated, leaving no increase unproven; see
`paired-thirty-third.json`.

Thirty direct pairs against `755f223b` gave index ratios 1.013x / 1.010x,
VSA 1.001x / 1.005x and USRCAT 0.999x / 0.996x on ChEMBL / NCI; lower
bounds were 1.009x / 1.004x, 0.999x / 0.997x and 0.996x / 0.991x. A 60-pair
USRCAT repeat gave 1.002x / 1.001x, lower bounds 0.999x / 0.994x. Ten pairs
for each of 16 small inputs gave minimum median ratios 1.704x, 1.310x and
1.376x with lower bounds 1.664x, 1.276x and 1.363x; this does not cover every
small input. All three APIs matched the base bit for bit on the 10,000-input
RDKit.js corpus. Reference and boundary tests, clippy and the wasm32 check
passed. Four of six 7x bounds remain unmet.

Changing the single-ring matrix cutoff from 24 atoms to 20 or 32 gave
preliminary native index ratios of 0.991x / 0.996x and 0.980x / 0.999x on
ChEMBL / NCI, respectively. Both checksum-only variants were reverted; see
`rejected-single-ring-boundaries-native.json`.

Sharing the cyclic-bond flags across the three descriptor-order shortcuts
gave preliminary native VSA ratios 0.996x / 1.004x, repeated at 0.993x /
1.001x on ChEMBL / NCI. The checksum-only trial was reverted; see
`rejected-shared-cyclic-native.json`.

Using packed atom and bond sets for small aromaticity verdicts gave native
VSA ratios 0.999x / 1.025x, 0.974x / 1.026x and 0.997x / 1.029x on
ChEMBL / NCI across three 30-pair trials. This was a checksum-only experiment;
the extra verdict path was reverted before bitwise or Python validation because
the ChEMBL results varied and the NCI gain was limited. See
`rejected-packed-verdict-native.json`.

Moving fused-ring Hückel scratch buffers into small vectors gave native VSA
ratios 1.001x / 0.998x, repeated at 0.995x / 0.998x on ChEMBL / NCI. This
checksum-only trial was reverted; see `rejected-huckel-smallvec-native.json`.

Short-circuiting fused-ring groups when every simple ring independently passes
the existing Hückel rule gave Python 30-pair first-call VSA ratios 0.999x /
1.025x against `131cb994` on ChEMBL / NCI (lower bounds 0.994x / 1.013x).
Warmed ratios were 1.002x / 1.002x, with confidence intervals including 1.
Against base, however, ChEMBL VSA median peak RSS was +80 KiB in 20 pairs
and +40 KiB in a 60-pair repeat. Although fixture outputs and 41 aromaticity
tests matched, the change was reverted: the memory condition is unproven and
both observed ChEMBL medians increased. See `rejected-singleton-huckel-direct.json`,
`rejected-singleton-huckel-warm.json`, `rejected-singleton-huckel-full.json`
and `rejected-singleton-huckel-memory-repeat.json`.

A neutral carbon/nitrogen/oxygen fast path for the RDKit-model gate gave
preliminary native VSA ratios 1.002x / 1.000x on ChEMBL / NCI. The
checksum-only trial was reverted; see `rejected-neutral-cno-gate-native.json`.

Keeping the tree/single-ring E-State accumulation in a local value gave
native index ratios 0.988x / 1.022x, repeated at 0.995x / 1.014x on
ChEMBL / NCI. Python 30-pair index ratios against `131cb994` were 0.985x /
0.978x, and a 60-pair repeat gave 0.983x / 0.976x. USRCAT, whose source was
unchanged, gave 0.987x / 0.971x and 0.982x / 0.974x in those runs. The
cause is unproven. The trial was reverted; see `rejected-tree-local-direct.json`,
`rejected-tree-local-indices-repeat.json` and `rejected-tree-local-usrcat-repeat.json`.

Preventing inlining of the tree/single-ring E-State helper gave native index
ratios 0.989x / 0.990x on ChEMBL / NCI. The checksum-only trial was reverted;
see `rejected-noinline-tree-native.json`.

A 24-row distance matrix specialization gave preliminary native index ratios
0.991x / 0.997x on ChEMBL / NCI. The checksum-only trial was reverted; see
`rejected-matrix24-native.json`.

Using a constant table of squared distances in SIMD E-State accumulation gave
native ratios 0.997x / 1.003x, repeated at 0.999x / 1.005x on ChEMBL / NCI.
The checksum-only trial was reverted; see `rejected-denominator-table-native.json`.

The thirty-fourth run compares base with `42f4973b`, wheel SHA-256
`0e617c583e616418e7f0f55fcc11bc1edcd210920d2efa7cf9fdd6038079082e`.
E-State distance rows now expand eight adjacency bits at a time from a constant
table; a test checks every table entry and the diagonal is reset after copying.
Twenty alternating process pairs gave ChEMBL speedups 7.693x, 4.132x and
7.636x, and NCI speedups 6.459x, 3.634x and 5.841x for indices, VSA and
USRCAT. Lower 95% bounds were 7.615x, 4.116x, 7.588x and 6.339x, 3.607x,
5.787x. All fixture outputs and parse outcomes matched. Median process peak RSS
changes were -152, -72 and -1,464 KiB on ChEMBL, and -168, -8,464 and -800
KiB on NCI. Previous measurements fluctuated, so the no-increase requirement
remains unproven; see `paired-thirty-fourth.json`.

Thirty direct pairs versus `131cb994` gave index ratios 1.028x / 1.040x,
VSA 1.004x / 1.014x and USRCAT 1.004x / 1.003x on ChEMBL / NCI; lower bounds
were 0.979x / 1.033x, 0.996x / 1.011x and 0.991x / 1.001x. A 60-pair index
repeat gave 1.014x / 1.036x with lower bounds 0.988x / 1.033x. The ChEMBL
intervals include 1. A preceding `chunks_exact_mut` form and its repeats are
recorded separately as `paired-adjacency-chunks-*.json`; the final version uses
`as_chunks_mut` and passed clippy.

Ten pairs for each of 16 small inputs gave minimum median ratios 1.781x, 1.285x
and 1.380x, with lower bounds 1.699x, 1.257x and 1.364x. All three APIs matched
base bit for bit on the independent 10,000-input RDKit.js corpus. Original
reference and boundary tests, clippy and the wasm32 check passed. The sample
does not prove non-regression for all small inputs; four 7x bounds remain unmet.

Zero-initializing the matrix before overwriting all used rows gave native index
ratios 0.997x / 1.006x, repeated at 1.002x / 1.009x on ChEMBL / NCI. This
checksum-only trial was reverted because the small gain did not justify making
correctness depend on unused rows remaining unread; see
`rejected-zero-matrix-native.json`.

Using four-bit rather than eight-bit adjacency blocks reduced the table from
2,048 to 64 bytes. Python 30-pair index ratios versus `42f4973b` were 0.988x /
0.956x on ChEMBL / NCI; a 60-pair repeat gave 0.997x / 0.968x. USRCAT ratios
were 0.987x / 0.968x and 0.982x / 0.974x, respectively. The cause of these
differences is unproven. Reference tests passed, but the trial was reverted;
see `rejected-four-bit-rows-direct.json`, `rejected-four-bit-rows-indices-repeat.json`
and `rejected-four-bit-rows-usrcat-repeat.json`.

Unrolling the eight-bit adjacency block copies gave preliminary native index
ratios 0.996x / 0.998x on ChEMBL / NCI. The checksum-only trial was reverted;
see `rejected-unrolled-adjacency-native.json`.

Skipping unreachable-distance checks for connected graphs of at most 16
atoms gave Python 30-pair index ratios 1.005x / 0.968x against `42f4973b` on
ChEMBL / NCI; a 60-pair repeat gave 1.019x / 0.961x. USRCAT ratios were
0.985x / 0.969x and 0.985x / 0.970x, respectively. The cause is unproven.
Reference tests passed but the trial was reverted. See
`rejected-connected-fast-direct.json`, `rejected-connected-fast-indices-repeat.json`
and `rejected-connected-fast-usrcat-repeat.json`.

Testing the unreachable distance sentinel directly, instead of normalizing
each copied row, gave Python 30-pair index ratios 1.001x / 0.997x against
`42f4973b` on ChEMBL / NCI. Both confidence intervals included 1. Reference
and boundary tests passed, but the trial was reverted because Python showed no
established gain. See `rejected-no-distance-normalization-direct.json`.

Preventing inlining of the Python E-State index method gave 30-pair ratios
between 1.000x and 1.005x for the three APIs across both fixtures versus
`42f4973b`. The change was reverted because the observed gains were small;
see `rejected-py-indices-noinline-direct.json`.

Replacing the small-graph USRCAT simultaneous traversal with a separate
bitset BFS from each source gave preliminary native ratios 0.717x / 0.778x on
ChEMBL / NCI. The checksum-only trial was reverted; see
`rejected-usrcat-per-source-native.json`.

The thirty-fifth run compares base with `9a28bb91`, wheel SHA-256
`fd133b012830f7cc055ccbea9a12b4efb8fd2e00e4f3a8a25ceebbfdf2100b4c`.
USRCAT swaps references to its frontier buffers between layers, rather than
copying the arrays. Twenty alternating pairs gave ChEMBL speedups of 7.747x,
4.196x and 7.658x, and NCI speedups of 6.484x, 3.641x and 5.858x for indices,
VSA and USRCAT. Lower 95% bounds were 7.635x, 4.154x, 7.587x and 6.427x,
3.632x, 5.841x. All fixture outputs and parse outcomes matched. Median process
peak RSS changes were -176, -96 and -1,464 KiB on ChEMBL, and -144, -8,496
and -760 KiB on NCI. Whole-process measurements fluctuate, so the no-increase
condition remains unproven; see `paired-thirty-fifth.json`.

Thirty direct pairs versus `42f4973b` gave USRCAT ratios 1.024x / 1.012x on
ChEMBL / NCI (lower bounds 1.017x / 1.004x); a 60-pair repeat gave 1.019x /
1.010x (lower bounds 1.016x / 1.006x). NCI VSA ratios were 1.000x in the
30-pair run, 0.996x in one 60-pair repeat (95% interval below 1), and 1.001x
in another 60-pair repeat (interval includes 1). The data do not establish
whether a small VSA regression exists. Raw comparisons are in
`paired-frontier-reference-*.json`.

Ten pairs for each of 16 small inputs gave minimum median ratios 1.781x,
1.286x and 1.367x with lower bounds 1.734x, 1.259x and 1.354x. All three
APIs matched base bit for bit on the independent 10,000-input RDKit.js corpus.
Reference, boundary, clippy and wasm32 checks passed. This sample does not
prove non-regression for every small input; four 7x bounds remain unmet.

The thirty-sixth run compares base with `0fdf36bf`, wheel SHA-256
`1c014c1bd4346f7780cf955c606e48af81d9e8e3a47d7b6ffbe482b55873681a`.
The explicit-hydrogen and 65–128-atom USRCAT traversals now also swap frontier
references. Twenty alternating pairs gave ChEMBL speedups 8.066x, 4.212x
and 7.721x and NCI speedups 6.543x, 3.650x and 5.902x for indices, VSA and
USRCAT; lower 95% bounds were 7.996x, 4.204x, 7.663x and 6.488x, 3.624x,
5.873x. Fixture outputs and parse outcomes matched. Median process peak RSS
changes were -128, -80 and -1,392 KiB on ChEMBL and -136, -8,464 and -752
KiB on NCI. Prior fluctuations mean the no-increase requirement is unproven.
See `paired-thirty-sixth.json`.

In ten paired processes for each of 16 small inputs against `9a28bb91`, the
explicit-H fused-ring USRCAT case improved 1.057x (lower bound 1.040x). Two
other cases had uncertain lower results and were repeated 60 times: benzene
gave 0.995x (95% interval includes 1) and acetic acid gave 0.992x (95% interval
approximately 0.989–0.997). Against base, the minimum median speedups across
the 16 cases were 1.686x, 1.310x and 1.357x for indices, VSA and USRCAT;
minimum lower bounds were 1.657x, 1.282x and 1.345x. These samples do not
prove non-regression on every small input. See `small-other-frontiers-*.json`
and `small-*-individual-thirty-sixth.json`.

A native preliminary comparison gave 1.193x for `[H]C1=CC2=CC=CC=C2C=C1`,
`[H]C1CC2CCC1C2`, `[2H]C1=NC=CC=C1` and `[H]C1CC2(CC1)CCC2O`, repeated 250
times each, and 1.022x for 80 ChEMBL inputs of 65–128 atoms with
more bonds than atoms, repeated six times. The generated input hashes were
`1470c789de5b36edf976b3496cdcd9f814aa0ef39a7bfd5bbce3496686651d3e` and
`e42cca93c28667cf70ebea77c133258bb86af8f99953a73ca9f6908ce611513b`;
these checksum-only measurements do not establish general speed. Raw pairs are
in `paired-other-frontiers-special-native.json`.

All three APIs matched base bit for bit on the independent 10,000-input
RDKit.js corpus. USRCAT reference, boundary, clippy and wasm32 checks passed;
four 7x bounds remain unmet.

The thirty-seventh run compares base with `68d85d6c`, wheel SHA-256
`0f03cee42ac5b006c0ccc124fff287da76e81a3d31a8ea51bb593ec7027fce92`.
USRCAT builds small-graph adjacency masks in one bond pass. Twenty alternating
pairs gave ChEMBL speedups 10.098x, 4.226x and 7.684x, and NCI speedups
6.511x, 3.651x and 5.960x for indices, VSA and USRCAT. Lower 95% bounds were
8.315x, 4.170x, 7.497x and 6.489x, 3.635x, 5.906x. ChEMBL index timings
varied substantially: a 30-pair repeat gave 8.043x (lower bound 8.028x);
the corresponding NCI repeat gave 6.548x (lower bound 6.511x). All fixture
outputs and parse outcomes matched. Median process peak RSS changes were -136,
-96 and -1,472 KiB on ChEMBL and -192, -8,504 and -736 KiB on NCI. Prior
fluctuations leave the no-increase condition unproven. See
`paired-thirty-seventh.json` and `paired-bond-adjacency-base-indices-repeat.json`.

Direct 30-pair USRCAT ratios versus `0fdf36bf` were 1.012x / 1.028x on
ChEMBL / NCI (lower bounds 1.007x / 1.020x); a 60-pair repeat gave 1.003x /
1.015x (lower bounds 0.981x / 1.006x). NCI index ratio was 0.992x in the
first run and 1.003x in a repeat, so its small difference remains uncertain.
Raw data are in `paired-bond-adjacency-*.json`.

Ten pairs for each of 16 small inputs gave minimum median ratios 1.716x,
1.265x and 1.377x with lower bounds 1.639x, 1.221x and 1.361x versus base.
All three APIs matched base bit for bit on the independent 10,000-input
RDKit.js corpus. Reference tests include self-bond and graph edits; clippy and
the wasm32 check passed. The small sample does not prove non-regression for
all inputs; four 7x bounds remain unmet.

Building 32-bit adjacency masks directly for small multicyclic USRCAT graphs
gave preliminary native ratios 0.987x / 0.984x on ChEMBL / NCI against the
bond-pass implementation. The checksum-only trial was reverted; see
`rejected-usrcat-direct-u32-native.json`.

Building the small E-State graph masks, degrees and valence sums in one bond
pass passed reference tests on the fixtures and 512 generated graphs including
self-bonds and dative bonds. Python 30-pair index ratios against `68d85d6c`
were 1.005x / 0.985x on ChEMBL / NCI; a 60-pair repeat gave 1.000x / 0.996x.
USRCAT ratios were 0.994x / 0.990x and 0.993x / 0.990x, respectively. The
trial was reverted; see `rejected-estate-bond-sums-direct.json`,
`rejected-estate-bond-sums-indices-repeat.json` and
`rejected-estate-bond-sums-usrcat-repeat.json`.

The thirty-eighth run compares base with `4fcbc7e1`, wheel SHA-256
`0f6718f7985460d5172f64b2db71548e59fb3790894d5ae73dbcd801edc4ad6b`.
The two-ring aromatic theta shortcut now accepts other short ring sizes when
both rings pass the same donor and Huckel rules. Its test compares with the
full aromaticity verdict, including more than ten non-six-ring fixture cases.
Twenty alternating pairs gave ChEMBL speedups 7.972x, 4.249x and 7.738x,
and NCI speedups 6.506x, 3.743x and 5.941x for indices, VSA and USRCAT.
The lower 95% bounds were 7.932x, 4.192x, 7.699x and 6.466x, 3.727x,
5.912x. Fixture outputs and parse outcomes matched. Median process peak RSS
changes were -136, -112 and -1,472 KiB on ChEMBL and -136, -8,576 and -712
KiB on NCI; prior fluctuations leave the no-increase condition unproven.
See `paired-thirty-eighth.json`.

Direct 30-pair VSA ratios against `68d85d6c` were 0.995x / 1.016x on
ChEMBL / NCI; a second run gave 1.000x / 1.022x. ChEMBL USRCAT was 0.992x
and 0.993x in those runs, so this small direct difference is retained as a
limitation. The warmed VSA ratios were 1.012x / 1.006x, with the NCI interval
including 1. See `paired-theta-general-*.json`. Ten pairs per each of 16
small inputs gave minimum median ratios 1.731x, 1.346x and 1.372x, with lower
bounds 1.655x, 1.330x and 1.349x versus base. These samples do not establish
non-regression on every input. See `small-*-thirty-eighth.json`.

All three APIs matched base bit for bit on the independent 10,000-input
RDKit.js corpus. Six other descriptors and SMILES after VSA matched base on
2,000 fixture inputs, hash `be9205401ac450591b93596a825e556ddf1fce8e5b9687a35aa5628bf87333c7`.
Perception tests, clippy and the wasm32 check passed. Four 7x bounds remain
unmet.

Initializing the small USRCAT traversal directly from the first neighbor
layer passed the distance reference test, but preliminary native ratios were
only 1.002x / 1.003x on ChEMBL / NCI. The checksum-only trial was reverted;
see `rejected-usrcat-initial-layer-native.txt`.

Skipping paired E-State contributions when both intrinsic values equal the
source value gave native ratios of 0.869x / 0.833x on ChEMBL / NCI. This
checksum-only trial was reverted; see `rejected-estate-equal-pairs-native.txt`.

Trying the two-ring theta shortcut before the disjoint-ring shortcuts gave
native VSA ratios 0.995x / 0.972x on ChEMBL / NCI. The checksum-only trial
was reverted; see `rejected-theta-first-native.txt`.

A two-ring theta shortcut that also evaluated partially aromatic ring pairs
passed its focused full-verdict corpus test, but native VSA ratios were
0.991x / 0.994x on ChEMBL / NCI. This checksum-only trial was reverted; see
`rejected-theta-partial-native.txt`.

Skipping the diagonal row updates in the small Floyd matrices gave native
E-State ratios 0.954x / 0.982x on ChEMBL / NCI. This checksum-only trial was
reverted; see `rejected-estate-skip-diagonal-native.txt`.

A shortcut for small fused systems whose short relevant rings all pass Hückel
was tested against `4fcbc7e1`. The full-verdict corpus test and 10,000 VSA
outputs matched. Python 30-pair VSA ratios were 0.992x / 1.024x on ChEMBL /
NCI, and 0.988x / 1.008x on repeat. Baseline 20-pair median RSS did not
increase in any of the six cases, but these observations do not prove the
memory condition. Restricting the shortcut to three-cycle graphs still gave
native ChEMBL ratios 0.996x and 0.992x and NCI 1.016x and 1.010x. Both
variants were reverted because of the ChEMBL slowdown and limited NCI gain;
see `rejected-multiring-*.json` and `rejected-multiring-rank3-native*.txt`.

Replacing the small-cycle degree array with bit masks passed the cycle-set
and Hückel reference tests, but native VSA ratios were 0.987x / 1.003x on
ChEMBL / NCI. A simplified mask variant gave 0.991x / 0.997x. These
checksum-only trials were reverted; see `rejected-cycle-degree-*-native.txt`.

Moving selected small-cycle rings instead of cloning them passed cycle-set
and Hückel reference tests, but gave native VSA ratios 0.993x / 0.999x on
ChEMBL / NCI. This checksum-only trial was reverted; see
`rejected-cycle-move-native.txt`.

A closed-form weighted-cycle calculation for cycles with at most two branch
roots passed fixture and generated cycle-size 3–64 distance-reference tests.
Thirty Python pairs against `4fcbc7e1` gave USRCAT ratios 1.006x / 1.003x
on ChEMBL / NCI (NCI interval includes 1). A 60-pair repeat gave 1.000x /
0.994x, with NCI lower bound 0.990x. It was reverted; see
`rejected-sparse-cycle-direct.json` and `rejected-sparse-cycle-repeat.json`.

Avoiding temporary combination vectors for singleton Hückel subsets passed
41 parity tests. Native VSA ratios were 1.001x / 0.992x on ChEMBL / NCI,
and 0.991x / 1.004x in a repeat. The checksum-only trial was reverted; see
`rejected-singleton-allocation-native*.txt`.

An allocation-free fused-subset connectivity check passed the 41 parity
tests, but native VSA ratios were 1.004x / 1.000x on ChEMBL / NCI. This
checksum-only trial was reverted; see `rejected-subset-connect-native.txt`.

A lookup table for common intrinsic-value pairs and short distances passed
22 E-State tests, including fixture comparisons, but gave native index ratios
0.987x / 0.963x on ChEMBL / NCI. The checksum-only trial was reverted; see
`rejected-estate-pair-table-native.txt`.

Iterating contiguous Floyd rows directly when all atoms are heavy passed the
original E-State reference tests. Native index ratios were 0.994x / 1.004x
on ChEMBL / NCI. This checksum-only trial was reverted; see
`rejected-contiguous-floyd-native.txt`.

Routing trees with at most 16 atoms through the tree distance shortcut passed
the original E-State reference tests, but native index ratios were 1.007x /
0.974x on ChEMBL / NCI. This checksum-only trial was reverted; see
`rejected-estate-small-tree-native.txt`.

The thirty-ninth run compares base with `55af94b4`, wheel SHA-256
`c24d7ca22c40fbeb9a5fdea534303b1de9bf8a9ea75bed55c34b2c1dc9322f2c`.
USRCAT now collects small-graph atom features during its hydrogen check;
partial counts are discarded when explicit hydrogen requires the fallback.
Twenty alternating pairs gave ChEMBL speedups 7.857x, 4.195x and 7.682x,
and NCI speedups 6.396x, 3.702x and 5.926x for indices, VSA and USRCAT.
Lower 95% bounds were 7.827x, 4.175x, 7.648x and 6.381x, 3.684x, 5.881x.
All fixture outputs and parse outcomes matched. Median process peak RSS
changes were -64, -56 and -1,464 KiB on ChEMBL and -128, -8,544 and -736
KiB on NCI. Prior fluctuations leave the no-increase criterion unproven.
See `paired-thirty-ninth.json`.

Against `4fcbc7e1`, direct 30-pair USRCAT ratios were 1.007x / 1.031x on
ChEMBL / NCI, lower bounds 1.001x / 1.019x. A 60-pair repeat gave 1.012x /
1.019x, lower bounds 1.010x / 1.013x. Other API direct results are in
`paired-fused-atom-scan-direct.json`; no material change was established.
Ten pairs for each of 16 small inputs gave minimum median ratios 1.809x,
1.339x and 1.370x, with minimum lower bounds 1.768x, 1.306x and 1.344x
against base. In 60 direct pairs versus `4fcbc7e1`, the cage,
naphthalene and `CCCCCCCCCCCC[H]` cases each measured 0.987x (lower bounds
0.985x, 0.984x and 0.982x); C measured 0.997x (lower bound 0.993x).
The hydrogen-tail case separately measured 3.815x against base (lower bound
3.799x). These samples do not establish non-regression for every input; see
`small-*-thirty-ninth.json` and `small-fused-scan-*.json`.

All three APIs matched base bit for bit on the independent 10,000-input
RDKit.js corpus. USRCAT original-reference, graph-edit, explicit-hydrogen
(including hydrogen at the end), boundary, clippy and wasm32 checks passed.
Four 7x bounds remain unmet.

Passing the atom reference directly into the USRCAT feature helper passed
reference tests. Against the preliminary fused-scan native build before its
large-graph guard adjustment, USRCAT ratios were 1.010x / 0.984x on ChEMBL /
NCI. This checksum-only trial was reverted; see
`rejected-usrcat-atom-reference-native.txt`.

A neutral-carbon feature shortcut passed the USRCAT reference tests and
matched the 10,000-input digest. Native USRCAT ratios against `55af94b4` were
1.015x / 1.023x on ChEMBL / NCI, repeated at 1.014x / 1.018x. Python
30-pair ratios were 1.003x / 0.989x, and 60-pair ratios were 1.000x / 0.998x
with intervals including 1. The change was reverted because a Python gain
was not established; see `rejected-usrcat-carbon-*.json`.

Reusing a Python zero only within the six USRCAT feature slots matched the
10,000-input digest, but 30-pair Python USRCAT ratios against `55af94b4` were
0.960x / 0.959x on ChEMBL / NCI. The trial was reverted; see
`rejected-python-feature-zero-direct.json`.

A connected-tree traversal and reverse subtree aggregation passed USRCAT
reference tests, but native ratios were 0.986x / 0.993x on ChEMBL / NCI.
The checksum-only trial was reverted; see `rejected-usrcat-tree-dfs-native.txt`.

Sharing the implicit-hydrogen calculation across aromatic donor and candidate
checks passed 41 parity tests. Native VSA ratios were 0.997x / 1.006x on
ChEMBL / NCI, and 1.004x / 1.007x on repeat. The checksum-only trial was
reverted; see `rejected-shared-hcount-native*.txt`.

A diagnostic-only wheel added `usrcat_allocation_probe`, which returns
`[0.0; 42]` without calculating a descriptor. In 20 alternating fresh-process
pairs on the same pre-parsed fixtures, the median actual USRCAT / zero-return
times were 7.052 / 2.369 ms for ChEMBL and 4.324 / 2.342 ms for NCI. The
probe performs Python method dispatch, float/list creation and result
retention, but does not return correct descriptors and is not a mathematical
lower bound. It was removed after measurement. Raw pairs are in
`profile-python-usrcat-allocation.txt`.

Inline small vectors for ring-detection DFS scratch storage passed the focused
ring and parity tests, but native VSA ratios were 0.979x / 0.990x on ChEMBL /
NCI. The checksum-only trial was reverted; see `rejected-ring-smallvec-native.txt`.

Reusing a static heavy-atom index slice for molecules without explicit
hydrogen passed the original E-State tests and the 10,000-input digest.
Native index ratios were 1.027x / 1.023x on ChEMBL / NCI, repeated at
1.025x / 1.021x. Python 30-pair index ratios against `55af94b4` were 0.998x /
0.986x and a 60-pair repeat gave 0.992x / 0.983x. NCI USRCAT was 0.966x
and 0.983x in the respective runs despite unchanged source; the cause is
unproven. The trial was reverted; see `rejected-static-heavy-*.json`.

Preventing inlining of the Rust E-State index function gave native index
ratios 0.999x / 0.991x on ChEMBL / NCI. This checksum-only trial was
reverted; see `rejected-estate-core-noinline-native.txt`.

A guarded neutral N/O donor-hydrogen shortcut passed the USRCAT reference
suite, but native ratios were 1.000x / 1.006x on ChEMBL / NCI. This
checksum-only trial was reverted; see `rejected-usrcat-donor-fast-native.txt`.

Checking the last E-State VSA bin first matched the 10,000-input digest. Native
VSA ratios were 1.007x / 1.008x on ChEMBL / NCI, repeated at 1.010x / 0.998x.
Python 30-pair VSA ratios against `55af94b4` were 0.999x / 1.000x, while
USRCAT ratios were 0.985x / 0.985x. The trial was reverted; see
`rejected-vsa-last-bin-direct.json`.

A contiguous-index E-State pair-accumulation path for small graphs without
hydrogen passed the original reference tests. Native ratios were 1.007x /
0.998x on ChEMBL / NCI, repeated at 1.014x / 1.007x. The checksum-only
trial was reverted; see `rejected-estate-contiguous-pairs-native*.txt`.

Reusing zero within the six Python feature slots through a direct iterator
matched the 10,000-input USRCAT digest, but 30-pair USRCAT ratios against
`55af94b4` were 0.994x / 0.966x on ChEMBL / NCI; NCI indices were 0.964x.
The trial was reverted; see `rejected-python-zero-iterator-direct.json`.

A diagnostic Python C-API list-construction variant reusing zero in the six
feature slots matched the 10,000-input USRCAT digest, but 30-pair USRCAT
ratios against `55af94b4` were 0.978x / 0.959x on ChEMBL / NCI; indices
were 0.981x / 0.953x. The unsafe trial was reverted; see
`rejected-python-ffi-zero-direct.json`.

Extending the isolated six-carbon-ring shortcut to neutral two-coordinate
nitrogen passed focused tests, but native VSA ratios were 0.993x / 1.006x
on ChEMBL / NCI. The checksum-only trial was reverted; see
`rejected-cn-six-native.txt`.

A weighted theta-core distance calculation with attached-tree pruning passed
the USRCAT corpus and boundary reference tests, but native ratios were
0.976x / 0.962x on ChEMBL / NCI. The checksum-only trial was reverted; see
`rejected-usrcat-theta-distance-native.txt`.

A precomputed small-neighbor table for the USRCAT bitset traversal passed
reference tests, but native ratios were 0.932x / 0.939x on ChEMBL / NCI.
The checksum-only trial was reverted; see `rejected-usrcat-neighbor-table-native.txt`.

Replacing E-State division by exact power-of-two multiplication for eligible
pairs passed the original reference tests, but native ratios were 0.958x /
0.936x on ChEMBL / NCI. The checksum-only trial was reverted; see
`rejected-estate-power-two-native.txt`.
