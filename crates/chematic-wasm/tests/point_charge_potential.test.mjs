// Build with `wasm-pack build crates/chematic-wasm --target nodejs --dev --features surface`.
// Run with CHEMATIC_WASM_NODE=<absolute path to chematic_wasm.js> node <this file>.
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
const wasm = createRequire(import.meta.url)(
  process.env.CHEMATIC_WASM_NODE ?? "../pkg-node/chematic_wasm.js",
);
const input = {sites:[{position:[0,0,0],charge_e:1}],origin:[1,0,0],
  axes:[[1,0,0],[0,1,0],[0,0,1]],shape:[2,1,1],epsilon_r:2};
const grid=JSON.parse(wasm.point_charge_potential_grid_json(JSON.stringify(input)));
assert.deepEqual(grid.shape,[2,1,1]);
assert.equal(grid.model,'classical_point_charges');
assert.equal(grid.potential_unit,'volt');
assert.equal(grid.value_order,'i_j_k_k_fastest');
assert.ok(Math.abs(grid.values[0]-7.19982273921275)<1e-12);
assert.ok(Math.abs(grid.values[1]-3.599911369606375)<1e-12);
assert.throws(()=>wasm.point_charge_potential_grid_json(JSON.stringify({...input,origin:[0,0,0]})),/CoincidentPoint/);
assert.throws(()=>wasm.point_charge_potential_grid_json(JSON.stringify({...input,shape:[251,1000,1]})),/ResourceLimit/);
console.log('WASM point-charge potential smoke passed');
