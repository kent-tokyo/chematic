# chematic for researchers

chematic is a pure-Rust cheminformatics engine with Python, Rust, JavaScript/
WebAssembly, and MCP entry points. Its core algorithms have
[machine-checked proofs](formal-verification.md) about reference models, and
the Rust code is tested against those models; the Rust code itself is not
proved. In practice, the same core implementation can be used in a local analysis, a Python
pipeline, and a browser or agent-facing tool while preserving explicit limits
and typed failures.

It is a good fit when the same bounded operation must run in a Python
pipeline, a Rust application, and a local browser tool. It is not a substitute
for every RDKit API or for experimentally validated property models. Start
with [When to choose chematic](choosing-chematic.md) if toolkit selection is
still open.

## Start with one reproducible result

```bash
python -m venv .venv
. .venv/bin/activate
pip install chematic
```

```python
import chematic

mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
print({"mw": mol.mw, "logp": mol.logp, "tpsa": mol.tpsa})
```

Pin the package version and record the input corpus, configuration, and
platform. Do not treat a descriptor agreement or benchmark result as a
universal guarantee: the scope is always the named metric, corpus, runtime,
and failure policy.

## Choose the right evidence

| Research question | Start here | Boundary |
| --- | --- | --- |
| Which results rest on a proof? | [formal verification](formal-verification.md) | Proofs are about models. Cite Rust results as tested against a proof, not as proved |
| Can I parse and screen a batch safely? | [error and resource limits](error-and-limits.md), [format matrix](format-capabilities.md) | Limits and rejected records are part of the result |
| Can I compare descriptors or fingerprints? | [validation](validation.md), [benchmark index](benchmark.md) | Compare only the pinned metric and corpus |
| Can I reproduce a release? | [release gate](v1.0-local-release-gate.md), [CHANGELOG](changelog.md) | Local evidence is not hosted or independent-review evidence |
| Can I replace an RDKit call? | [RDKit migration guide](rdkit-migration.md) | chematic is not a full RDKit clone; unsupported options fail explicitly |

RDKit-compatible ETKDGv3 embedding and MMFF94 optimization match RDKit on the
recorded ligand sets; other 3D paths are experimental. pKa/ADMET screening,
IUPAC name generation, rich reaction semantics and some canonicalization cases
remain experimental or bounded. Read the
compatibility and validation documents before using those paths in a paper.

## Citation

The repository contains a machine-readable [`CITATION.cff`](https://github.com/kent-tokyo/chematic/blob/main/CITATION.cff).
Cite the exact release used by the study, including the version and repository
URL. Once the GitHub repository is connected to Zenodo, use the version DOI for
the archived release and keep the Git commit or tag in the methods section.

## How to report a useful issue

Include the smallest reproducible input, chematic version, binding, feature
flags, expected behavior, observed output, and whether the case is a correctness
failure, an unsupported input, or a measurement gap. Remove proprietary or
unlicensed structures before submitting a fixture.
