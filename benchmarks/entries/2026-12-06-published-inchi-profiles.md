# Published wheel InChI profiles

The `Published InChI profiles` workflow runs on relevant pull request changes
or by manual dispatch. It downloads binary wheels from
PyPI on macOS arm64 and Linux x86-64 and compares all three standard InChI profiles against
RDKit 2026.09.3. It verifies the corpus hash, loaded extension bytes against
the downloaded wheels, and writes wheel, extension, corpus and script hashes
to its output. The pinned 10,000-row corpus has one RDKit non-output at
zero-based row 8341. The check fails for any other skipped reference row,
any chematic error or any mismatch among the 9,999 comparable outputs.

On macOS arm64, CPython 3.13, published chematic 1.3.0 and RDKit 2026.09.3
wheels, all three profiles matched all 9,999 comparable outputs. The wheel
SHA-256 values were `31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590`
and `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`,
respectively. The corpus was used during development; this is a regression
check, not an independent estimate of general InChI correctness. Linux x86-64
CPython 3.13 wheels for both versions were found on PyPI, but the Linux job
has not yet been run. Windows and WASM are not covered by this workflow.
