# chemilva (Python)

`import chemilva` gives `sds`, `ghs`, `regulatory` and `evaluate_mixture`. See [the Chemilva documentation](https://github.com/kent-tokyo/chematic/blob/main/docs/chemilva/README.md).

## `chemilva.mhlw` (optional build)

Converts SDS documents to the MHLW standard JSON and validates it. It is the
former `sdsforge` Python package; `import sdsforge` becomes
`from chemilva import mhlw`. The default wheel does not include it because it
adds HTTP, PDF and office-file dependencies:

```sh
maturin build --release -m crates/chemilva-py/Cargo.toml --features mhlw
```

```python
from chemilva import mhlw

findings = mhlw.validate(data)  # offline
data = mhlw.to_json("sds.pdf", backend="local", model="...", lang="ja")  # LLM
```

`to_json*` sends the document text to the backend you choose. `chemilva.mhlw.eval`
needs `pandas` and `tqdm`; `chemilva.mhlw.causasv_bridge` also needs `causasv`
and `scikit-learn`.
