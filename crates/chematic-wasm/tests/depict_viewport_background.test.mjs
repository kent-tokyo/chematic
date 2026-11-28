// #1328: an opaque background fills the whole requested viewport (no
// transparent letterbox margins); `transparent` stays transparent.
import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../../..");
const wasm = await import(path.join(root, "crates/chematic-wasm/pkg-node/chematic_wasm.js"));

function render(smiles, w, h, bg) {
  const parsed = wasm.parse_smiles(smiles);
  const molecule = parsed.rdkit_parsed();
  const options = new wasm.DepictOptions();
  options.set_width(w);
  options.set_height(h);
  options.set_background(bg);
  const svg = molecule.depict_svg_opts(options);
  options.free();
  molecule.free();
  parsed.free();
  return svg;
}

for (const [w, h] of [[320, 220], [120, 400], [300, 300]]) {
  for (const smiles of ["O", "CCO", "c1ccccc1"]) {
    const svg = render(smiles, w, h, "#ffffff");
    assert.ok(svg.includes(`width="${w}" height="${h}"`), svg);
    const vb = svg.match(/viewBox="([^"]+)"/)[1].split(/\s+/).map(Number);
    assert.ok(Math.abs(vb[2] / vb[3] - w / h) < 0.01, `${smiles} ${w}x${h}: ${vb}`);
    const rect = svg.split("\n")[1].match(/<rect x="([^"]+)" y="([^"]+)" width="([^"]+)" height="([^"]+)" fill="#ffffff"/);
    assert.ok(rect, svg);
    rect.slice(1).map(Number).forEach((v, i) => assert.ok(Math.abs(v - vb[i]) < 0.011, `${v} vs ${vb[i]}`));
  }
}

const transparent = render("O", 320, 220, "transparent");
assert.ok(!transparent.includes("<rect"), transparent);
