import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));

const parsed = JSON.parse(wasm.parse_cxsmiles_json('C/C=C/C=C/C |w:3.2|'));
assert.deepEqual(parsed.wavyBonds, [[2, 3]]);
const normalized = wasm.normalize_cxsmiles_wavy_checked('C/C=C/C=C/C |w:3.2|');
const result = JSON.parse(wasm.parse_cxsmiles_json(normalized));
assert.equal(result.wavyBonds.length, 1);
assert.notEqual(result.wavyBonds[0][1], null);
assert.deepEqual(JSON.parse(wasm.parse_cxsmiles_json('CC |w:0|')).wavyBonds, [[0, null]]);
assert.throws(() => wasm.normalize_cxsmiles_wavy_checked('CC |w:0|'));
assert.throws(() => wasm.normalize_cxsmiles_wavy_checked('C/C=C/C |w:1.1|'));
console.log('CX wavy WASM checks passed');

const coordsInput = 'CC(O)F |(1,2,3;4,5,6;7,8,9;10,11,12),w:1.0|';
const coordMeta = JSON.parse(wasm.parse_cxsmiles_json(coordsInput));
assert.deepEqual(coordMeta.coordinates, [[1,2,3],[4,5,6],[7,8,9],[10,11,12]]);
const coordOutput = wasm.normalize_cxsmiles_wavy_checked(coordsInput);
assert.equal(JSON.parse(wasm.parse_cxsmiles_json(coordOutput)).coordinates.length, 4);
assert.throws(() => wasm.normalize_cxsmiles_wavy_checked('CC |(0,0,0;1,0,0),wU:2.0|'));
assert.throws(() => wasm.parse_cxsmiles_json('CC |(nan,0,0;1,0,0)|'));

const mixed = 'C[C@H](F)C(O)Cl |(1.40432,-0.164007,0.149146;0.198588,0.326738,-0.609466;0.137733,1.70435,-0.355314;-1.09235,-0.270811,-0.0987908;-1.21638,0.092116,1.22857;-1.1382,-2.03632,-0.2716),wU:1.0,w:3.3|';
const mixedParsed = JSON.parse(wasm.parse_cxsmiles_json(mixed));
assert.deepEqual(mixedParsed.wedges, [[1,0,true]]);
const mixedResult = JSON.parse(wasm.parse_cxsmiles_json(wasm.normalize_cxsmiles_wavy_checked(mixed)));
assert.equal(mixedResult.wedges.length, 1);
assert.equal(mixedResult.wavyBonds.length, 1);
const grouped = 'C[C@H](F)C(O)Cl |(1.40432,-0.164007,0.149146;0.198588,0.326738,-0.609466;0.137733,1.70435,-0.355314;-1.09235,-0.270811,-0.0987908;-1.21638,0.092116,1.22857;-1.1382,-2.03632,-0.2716),wU:1.0,w:3.3,&1:1|';
assert.match(wasm.normalize_cxsmiles_wavy_checked(grouped), /&1:\d/);
assert.throws(() => wasm.normalize_cxsmiles_wavy_checked('C[C@H](F)[C@H](O)Cl |&1:1,3,w:3.3|'));

for (const source of ['CC |w:0.99|', 'CC |w:2.0|', 'CC |w:bad|',
                      'CC |w:|', 'CC |w:0|', 'CC |Z:99|']) {
  assert.throws(() => wasm.normalize_cxsmiles_wavy_checked(source));
}
assert.equal(JSON.parse(wasm.parse_cxsmiles_json('CC |w:0.99|')).atomCount, 2);

for (const source of ['C~O |Z:0|', 'CC(~O)N |Z:1|', 'C1CCCCC1 |Z:5|', 'C~C~O |Z:0,1|']) {
  const before = JSON.parse(wasm.parse_cxsmiles_json(source));
  const after = JSON.parse(wasm.parse_cxsmiles_json(wasm.normalize_cxsmiles_wavy_checked(source)));
  assert.equal(after.zeroBonds.length, before.zeroBonds.length);
}
for (const source of ['CCC |Z:0,0|', 'CC |Z:|', 'CC |Z:0,w:0.0|']) {
  assert.throws(() => wasm.normalize_cxsmiles_wavy_checked(source));
}

for (const source of ['N[Cu+2] |C:0.0|', 'N[Cu+2] |C:1.0|', 'CN[Cu+2] |C:1.1,Z:0|']) {
  const output = wasm.normalize_cxsmiles_wavy_checked(source);
  assert.match(output, /<\-|\->/);
}
for (const source of ['N[Cu+2] |C:0.99|', 'N[Cu+2] |C:9.0|', 'N[Cu+2] |C:0|',
                      'N[Cu+2] |C:|', 'N[Cu+2] |C:0.0,1.0|', 'N[Cu+2] |C:0.0,Z:0|',
                      'N[Cu+2] |Z:0,C:0.0|']) {
  assert.throws(() => wasm.normalize_cxsmiles_wavy_checked(source));
}
