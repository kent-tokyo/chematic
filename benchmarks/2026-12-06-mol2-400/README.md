# MOL2 read-back classification for the first 400 molecules

The first 400 nonempty records of the exposed `rdkit-js-browser-10k-v1.smi`
corpus were converted from SMILES to MOL2 with the public npm
`@kent-tokyo/chematic` 1.3.0 WASM package in Node. RDKit 2026.09.3 read the
MOL2 and generated canonical SMILES. The RDKit input SMILES was canonicalized
with the same build. In all 400 rows conversion and parsing succeeded.

| Result | Molecules |
|---|---:|
| Canonical isomeric SMILES identical | 307 |
| Same nonisomeric SMILES, different isomeric SMILES | 90 |
| Different nonisomeric SMILES | 3 |

For the 90 same-nonisomeric rows, compare RDKit atom chiral tags after matching
input and output without chirality. The two counts below overlap in 15 rows.

| Observed tag change | Molecules |
|---|---:|
| At least one specified input atom tag absent after read-back | 73 |
| At least one output atom tag absent from input | 32 |
| Both | 15 |

All 32 newly tagged atoms in this bounded set were marked square-planar by
RDKit, 29 on sulfur and three on phosphorus. These are parser-assigned tags in
a 2D-coordinate MOL2, not evidence of a specified input configuration. The
three rows with different nonisomeric SMILES contain phosphorus with explicit
hydrogen on read-back. Their output also has RDKit-assigned phosphorus stereo;
the cause of each representation difference requires separate analysis. No
isotope mismatch or bond stereo *count* mismatch was detected among the 90
same-nonisomeric rows.

This is a diagnostic, not a complete chemical adjudication. It uses up to
1,000 graph matches and chooses a mapping minimizing added and lost atom tags.
Symmetric molecules can have multiple mappings. Tag presence does not prove
configuration identity, and equality of bond stereo counts does not prove
matching E/Z assignments. The three nonisomeric differences are not labeled as
chemical graph errors. The 400-row corpus is exposed development data and is not
a holdout. `report.json` lists all 93 differing rows and their flags.

## Reproduction

Download and extract the published npm tarball, then run from the repository
root. The exporter takes absolute paths to the npm JavaScript and WASM files:

```sh
node benchmarks/2026-12-06-mol2-400/export.mjs \
  /path/to/chematic_wasm.js /path/to/chematic_wasm_bg.wasm \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/mol2-400.json
python benchmarks/2026-12-06-mol2-400/classify.py /tmp/mol2-400.json /tmp/report.json
```

The report was produced with RDKit 2026.09.3 on macOS arm64, CPython 3.13.6,
Node and the public npm 1.3.0 WASM. Hashes:

- npm tarball SHA-256 `68cbd55c883b69c1362b7e548bfb820537dc89ec6c566b655035e59b9d209920`
- WASM SHA-256 `388916a4a16631f2e457792e27ec185257573f4f16ef600ccfbefdd795555a18`
- corpus SHA-256 `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`
- export JSON SHA-256 `7d4da64cf95e052525c2be7fa193bc4bd0b797e71a980cdf6cbb9c97cffbf14a`
