# Installation

Choose the package for your runtime. Each example parses benzene and prints
its formula or atom count.

## Python

Use Python 3.9 or later. On a platform with a compatible wheel, pip installs
the native extension and NumPy without a local compiler. To require a wheel
and avoid a source build, run this in a virtual environment:

```bash
python -m pip install --only-binary=:all: chematic
```

Releases after 1.3.15 also include Linux riscv64 wheels for Python 3.12 to
3.14, and releases after 1.3.17 for 3.15 too (glibc 2.31 or later). They are tested under emulation, not on RISC-V
hardware. PyPI has no riscv64 wheel for NumPy, so add the
[RISE package index](https://pypi.riseproject.dev/) to avoid compiling NumPy:

```bash
python -m pip install --prefer-binary --extra-index-url https://pypi.riseproject.dev/simple/ chematic
```

Alternatively, install from conda-forge (Linux x86-64, macOS on Intel
and Apple silicon, and Windows):

```bash
conda install -c conda-forge chematic
```

```python
import chematic

print(chematic.__version__)
mol = chematic.from_smiles("c1ccccc1")
print(mol.formula)  # C6H6
```

Continue with the [Python quick start](quickstart.md). If pip cannot find a
matching wheel, check the [PyPI files](https://pypi.org/project/chematic/#files)
for your Python version, operating system and CPU architecture.

## Rust

In a Cargo project, enable the modules you use. The umbrella crate has no
default features. For parsing alone, run `cargo add chematic --features smiles`.
The following setup also enables the descriptors used on the home page:

```bash
cargo add chematic --features smiles,chem
```

```rust
fn main() {
    let mol = chematic::smiles::parse("c1ccccc1").expect("valid SMILES");
    println!("{}", mol.atom_count()); // 6
}
```

See the [Rust service example](../use-cases/rust-server.md) for fingerprints
and SDF input.

## Browser

For file formats, 3D and the [browser examples](../use-cases/browser-app.md),
install the full package with `npm install @kent-tokyo/chematic`. In a browser
project that bundles ES modules and serves the WASM asset, use:

```js
import init, { parse_smiles } from "@kent-tokyo/chematic";

await init();
const mol = parse_smiles("c1ccccc1");
console.log(mol.formula()); // C6H6
mol.free();
```

For SMILES, SMARTS, fingerprints, common descriptors and SVG, you can install
`npm install @kent-tokyo/chematic-lite` instead. The [lite API](https://www.npmjs.com/package/@kent-tokyo/chematic-lite)
uses camelCase names such as `parseSmiles` and `molecularWeight`.

## Node.js

Install the full package with `npm install @kent-tokyo/chematic`. Save the
following as `benzene.mjs` and run `node benzene.mjs` on Node.js 22 or later.
Read the WASM file from the installed package because Node's fetch API
cannot load a local file URL.

```js
import { readFile } from "node:fs/promises";
import init, { parse_smiles } from "@kent-tokyo/chematic";

const asset = import.meta.resolve("@kent-tokyo/chematic/chematic_wasm_bg.wasm");
await init({ module_or_path: await readFile(new URL(asset)) });
const mol = parse_smiles("c1ccccc1");
console.log(mol.formula()); // C6H6
mol.free();
```

## Build the Python extension from source

Use Rust 1.88 or later and a C compiler for the bundled native InChI library.
The commands below build the current checkout. To reproduce a release,
check out its tag before running maturin.

```bash
git clone https://github.com/kent-tokyo/chematic
cd chematic/crates/chematic-py
python -m venv .venv
source .venv/bin/activate
python -m pip install "maturin>=1.5,<2"
maturin develop --release
```

On Windows PowerShell, activate the environment with
`.\.venv\Scripts\Activate.ps1`.
