// #1362: bond highlights use the requested color and keep the bond order.
import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../../..");
const wasm = await import(path.join(root, "crates/chematic-wasm/pkg-node/chematic_wasm.js"));

const blackStrokes = (svg) => (svg.match(/stroke="black"/g) ?? []).length;
const plain = wasm.smiles_to_svg_highlighted("CC=C", [], [], "");
assert.equal(blackStrokes(plain), 3); // single + two lines of the double bond

const svg = wasm.smiles_to_svg_highlighted("CC=C", [], [1], "#d33d3d");
assert.match(svg, /class="bond-highlight"[^>]*stroke="#d33d3d"/);
assert.doesNotMatch(svg, /#FF8C00/);
assert.equal(blackStrokes(svg), 3);

const fallback = wasm.smiles_to_svg_highlighted("CC=C", [], [1], "");
assert.match(fallback, /class="bond-highlight"[^>]*stroke="#FF8C00"/);
console.log("depict_bond_highlight ok");
