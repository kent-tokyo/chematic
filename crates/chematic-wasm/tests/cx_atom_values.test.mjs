import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));
const source = 'CO |$C1;O2$,$_AV:a&#59;b;x&#58;y$|';
const parsed = JSON.parse(wasm.parse_cxsmiles_json(source));
assert.deepEqual(parsed.atomLabels, ['C1', 'O2']);
assert.deepEqual(parsed.atomValues, ['a;b', 'x:y']);
const roundtrip = JSON.parse(wasm.parse_cxsmiles_json(wasm.normalize_cxsmiles_wavy_checked(source)));
assert.deepEqual(roundtrip.atomValues, ['a;b', 'x:y']);
assert.deepEqual(roundtrip.atomLabels, ['C1', 'O2']);
assert.throws(() => wasm.normalize_cxsmiles_wavy_checked('CO |$_AV:a;b;c$|'));
assert.throws(() => wasm.normalize_cxsmiles_wavy_checked('CO |$_AV:a;b$,atomProp:0.molFileValue.c|'));
console.log('CX atom value WASM checks passed');

const entities = 'CO |$a&#59;b;O$,atomProp:0.k&#46;ey.v&#58;al,$_AV:x;y$|';
const entityParsed = JSON.parse(wasm.parse_cxsmiles_json(entities));
assert.deepEqual(entityParsed.atomLabels, ['a;b', 'O']);
assert.deepEqual(entityParsed.atomValues, ['x', 'y']);
const entityRoundtrip = JSON.parse(wasm.parse_cxsmiles_json(wasm.normalize_cxsmiles_wavy_checked(entities)));
assert.deepEqual(entityRoundtrip.atomLabels, entityParsed.atomLabels);
assert.deepEqual(entityRoundtrip.atomProps, entityParsed.atomProps);
assert.deepEqual(entityRoundtrip.atomValues, entityParsed.atomValues);

for (const unknown of ['CC |Sg:n:0,1:foo|', 'CO |$a;b$,m:0:1|', 'CC |^1:0,1|', 'CC |^9:0|']) {
    assert.throws(() => wasm.normalize_cxsmiles_wavy_checked(unknown), /unsupported or unrecognized CX field/);
}
assert.equal(JSON.parse(wasm.parse_cxsmiles_json('CC |m:0:1|')).atomCount, 2);

for (const invalid of ['CO |$a;b;c$|', 'CO |$a&#999999999;;O$|',
                       'CO |atomProp:2.key.value|', 'CO |atomProp:0.key|',
                       'CO |atomProp:0..value|', 'CO |atomProp:0.key.&#0;|',
                       'CO |^1:2|', 'CO |^1:0,^2:0|']) {
    assert.throws(() => wasm.normalize_cxsmiles_wavy_checked(invalid));
}
