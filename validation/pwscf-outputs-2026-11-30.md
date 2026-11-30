# Quantum ESPRESSO pw.x outputs vs ASE and Open Babel — 2026-11-30

```sh
cargo build --release -p chematic-mol --example pwscf_probe
python3 scripts/validation/pwscf_outputs.py --cache /tmp/qe --obabel obabel
```

Corpus: all 282 `test-suite/pw_*/benchmark.out*` files of Quantum ESPRESSO
(GitLab `QEF/q-e`, commit `15288d079e9cddf9028477aa0fe16068824296c9`, one
`archive.tar.gz?path=test-suite` download, SHA-256
`d78cc76118d1bc8cf28e7f8894be352293c9065ede55be013b12f064d687f753`): scf,
nscf, relax, vc-relax, md, EXX/hybrid, LDA+U, noncollinear and cluster runs
of `pw.x` 7.x/8.0dev. Comparators: ASE 3.30.0
`read(format="espresso-out", index=":", results_required=False)` in ASE's
2006 units (as its reader uses), and Open Babel 3.1.0 `obabel -ipwscf`.

| Check | Result |
|---|---|
| Read | 282 / 282 (1,045 configurations, 989 with results) |
| Files ASE reads | 273 / 282 |
| Same number of configurations as ASE | 273 / 273 |
| Elements, positions and cell equal to ASE (1e-6 Å) | 1,036 / 1,036 |
| Forces equal (1e-8 Ry/bohr) | 820 / 820 |
| Stress equal (1e-8 Ry/bohr³) | 321 / 321 |
| Total energy equal (1e-8 Ry) | 933 / 980 |
| Open Babel returns a molecule | 38 / 282 |
| Open Babel last geometry equal (1e-4 Å) | 29 / 38 |

The 47 energy differences are hybrid-functional (EXX) runs, which print
several total energies for one configuration (`!` per outer loop, `!!` when
converged). ASE reports the first; chematic reports the last, converged one.

ASE fails on 9 files: `UnboundLocalError` on the three `pw_cluster` runs
that print a dipole without `edir`, and an `AssertionError` on six `pw_lda+U`
runs (Hubbard occupations). chematic reads all nine.

Open Babel defects:

- It reads only `ATOMIC_POSITIONS` cards, so the 240 single-point runs
  (header positions only) give no molecule, nor do 4 cluster runs.
- It does not convert `ATOMIC_POSITIONS (bohr)` to Å: all 9 bohr files
  among the 38 differ by a factor of 1.89.
- It drops an atom whose line ends with `if_pos` flags (`0 0 0`): 3 of the
  9 also lose an atom.
