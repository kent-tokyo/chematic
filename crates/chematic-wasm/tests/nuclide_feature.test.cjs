// Pass feature-enabled and default Node package directories, in that order.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');

if (process.argv.length !== 4) throw new Error('pass enabled and default package directories');
const [enabled, minimal] = process.argv.slice(2).map(dir => path.resolve(dir));
const load = dir => require(path.join(dir, 'chematic_wasm.js'));
const declarations = dir => fs.readFileSync(path.join(dir, 'chematic_wasm.d.ts'), 'utf8');
assert.equal(typeof load(enabled).nuclide_info_json, 'function');
assert.equal(typeof load(minimal).nuclide_info_json, 'undefined');
assert.match(declarations(enabled), /\bnuclide_info_json\b/);
assert.doesNotMatch(declarations(minimal), /\bnuclide_info_json\b/);
console.log('Nuclear data feature boundary passed');
