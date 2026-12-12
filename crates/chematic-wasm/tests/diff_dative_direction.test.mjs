import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {fileURLToPath} from 'node:url';
const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));
for (const [left, right, same] of [
  ['[C]->[N]', '[C]<-[N]', false],
  ['[O-]->[Cu+2]', '[O-]<-[Cu+2]', false],
  ['[C]->[N]', '[N]<-[C]', true],
  ['[C]->[C]', '[C]<-[C]', true],
]) {
  const a = wasm.parse_smiles(left), b = wasm.parse_smiles(right);
  try {
    const diff = JSON.parse(wasm.diff_molecules_json(a, b));
    assert.equal(diff.same, same, `${left} vs ${right}`);
    if (!same) assert.equal(diff.aspects.find(x => x.aspect === 'bond_orders').status, 'changed');
  } finally { a.free(); b.free(); }
}
console.log('Dative direction comparison passed');
for (const target of ['[C]->[C]->[C-]', '[C-]<-[C]<-[C]']) {
  const a = wasm.parse_smiles('[C]->[C]->[C]'), b = wasm.parse_smiles(target);
  try {
    const diff = JSON.parse(wasm.diff_molecules_json(a, b));
    assert.equal(diff.aspects.find(x => x.aspect === 'charges').status, 'changed');
    assert.equal(diff.aspects.find(x => x.aspect === 'bond_orders').status, 'preserved');
  } finally { a.free(); b.free(); }
}
for (const target of ['C1=CCC=CC1', 'C1CCCCC1']) {
  const a = wasm.parse_smiles('c1ccccc1'), b = wasm.parse_smiles(target);
  try {
    const diff = JSON.parse(wasm.diff_molecules_json(a, b));
    assert.equal(diff.aspects.find(x => x.aspect === 'bond_orders').status, 'changed');
  } finally { a.free(); b.free(); }
}
