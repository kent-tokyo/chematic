# When to choose chematic

Choose chematic when you need to know what a result's correctness rests on, or
when a chemistry feature must run locally in a browser, fit inside a Rust
application, or behave the same through Python, Node, and WebAssembly. It is designed for bounded operations whose failures,
unsupported inputs, and information loss must remain visible.

Do not choose it only because a microbenchmark is fast. Start from the
operation, required chemistry, deployment target, and acceptable failure
policy, then verify the exact package on your own data.

## Good fits

| Need | Why chematic fits | Start here |
|---|---|---|
| Search, matching or graph edits whose silent errors would be costly | Core algorithms have machine-checked proofs about reference models, and the Rust code is tested against those models. The Rust code itself is not proved | [Formal verification](formal-verification.md) |
| A browser tool that keeps structures on the user's device | Supported parsing, descriptors, fingerprints, search, and depiction run in WebAssembly without a chematic backend | [Browser integration](../use-cases/browser-app.md) · [Explorer](https://kent-tokyo.github.io/chematic/explorer/) |
| A Rust service without a Python or C++ runtime | The Rust crates can be embedded directly and expose typed errors and resource limits | [Rust server guide](../use-cases/rust-server.md) |
| A Python batch pipeline with explicit rejected rows | Wheels share the Rust core; batch and streaming APIs can retain source indices and failures | [Batch analysis](../use-cases/batch-analysis.md) |
| One chemistry core across native and browser products | Rust, Python, Node, and WebAssembly bindings are built around the same implementation | [Language bindings](language-bindings.md) |
| An agent that must receive structured chemistry errors | The local MCP server returns named tools and machine-readable failures | [MCP guide](../use-cases/ai-drug-discovery.md) |
| A measured migration of selected RDKit calls | Named compatibility profiles, validation records, and typed unsupported cases make the boundary reviewable | [RDKit migration](rdkit-migration.md) |

What other projects have recorded about using or measuring chematic is listed in
[use and evaluation by other projects](external-evaluations.md).

To use chematic for one step of an RDKit, pandas, scikit-learn, DeepChem or
KNIME workflow, see [using it with those tools](../use-cases/python-ecosystem.md).

## When another toolkit is the better default

- Choose **RDKit** when maximum chemistry breadth, its Python ecosystem, or an
  API outside chematic's declared compatibility profiles is required.
- Choose **Open Babel** when broad command-line file conversion or one of its
  long-tail formats matters more than chematic's typed semantic-loss reports.
- Use a specialized library when you need production pKa/ADMET prediction,
  broad Markush/polymer chemistry, rich CDXML editing, or a 3D method outside
  the [ETKDGv3, MMFF94/UFF and alignment functions](3d-rdkit.md).

For a side-by-side summary with measured numbers, see
[chematic vs RDKit](rdkit-comparison.md).

This is a selection guide, not a claim that one toolkit is universally
better. A project can also use chematic for a local browser or Rust path while
retaining RDKit or Open Babel for unsupported work.

## Verify one operation before adopting

1. Pin the chematic and comparator versions.
2. Run the exact operation on representative inputs, including invalid and
   unsupported cases.
3. Count successes, refusals, unsupported rows, and errors separately.
4. Compare outputs before comparing speed.
5. Record the host, options, corpus hash, and package hash.

The [validation report](validation.md) lists current denominators. The
[benchmark method](benchmark.md) explains equal-work timing, and the
[compatibility scope](compatibility-scope.md) identifies bounded or
experimental chemistry. Dated records are retained in the
[benchmark index](https://github.com/kent-tokyo/chematic/tree/main/benchmarks).

## Minimal Python check

```bash
pip install chematic
```

Record the installed version (`pip show chematic`) with your results.

```python
import chematic

mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
print({"mw": mol.mw, "tpsa": mol.tpsa, "qed": mol.qed})
print(mol.has_substructure("[OH]"))
```

For production evaluation, keep the input identifier beside every result and
do not silently replace a rejected structure with a modified one.
