// Helper for distributed_trajectory_parity.py, using the chematic WASM package
// (nodejs target, built with --features trajectory).
//   node trajectory_wasm_io.cjs PKG read FILE FORMAT      -> frame JSON on stdout
//   node trajectory_wasm_io.cjs PKG write JSONFILE FORMAT OUT
const path = require('node:path');
const fs = require('node:fs');
const [pkg, mode, file, format, out] = process.argv.slice(2);
const w = require(path.resolve(pkg, 'chematic_wasm.js'));
if (mode === 'read') {
  process.stdout.write(w.read_trajectory_json(fs.readFileSync(file), format, 'cosines'));
} else {
  fs.writeFileSync(out, w.write_trajectory(fs.readFileSync(file, 'utf8'), format));
}
