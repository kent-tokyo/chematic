// #1327: atom-label text colors are configurable independently of highlights.
import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../../..");
const wasm = await import(path.join(root, "crates/chematic-wasm/pkg-node/chematic_wasm.js"));

const parsed = wasm.parse_smiles("CCO");
const molecule = parsed.rdkit_parsed();
const options = new wasm.DepictOptions();
options.set_background("#0e2231");
options.set_dark(true);
options.set_atom_color(2, "#007a00");

const label = (svg) => svg.match(/<text[^>]*fill="([^"]+)"[^>]*>OH<\/text>/)[1];
assert.equal(label(molecule.depict_svg_opts(options)), "#FF0D0D");

assert.equal(options.use_accessible_label_palette("dark"), true);
let svg = molecule.depict_svg_opts(options);
assert.equal(label(svg), "#FF8A8A");
assert.match(svg, /fill="#007a00" opacity="0.5"/); // highlight unchanged

options.set_atom_label_color(2, "#FFFFFF");
assert.equal(label(molecule.depict_svg_opts(options)), "#FFFFFF");

options.clear_label_colors();
options.set_element_label_color(8, "#C41E1E");
assert.equal(label(molecule.depict_svg_opts(options)), "#C41E1E");
assert.equal(options.use_accessible_label_palette("neon"), false);

options.free();
molecule.free();
parsed.free();
