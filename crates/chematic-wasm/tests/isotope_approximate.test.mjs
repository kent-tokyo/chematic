// Build a nodejs WASM package, then set CHEMATIC_WASM_NODE to its JS entry.
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
const wasm = createRequire(import.meta.url)(
  process.env.CHEMATIC_WASM_NODE ?? "../pkg-node/chematic_wasm.js",
);
const water=wasm.parse_smiles('O');
const result=JSON.parse(water.isotope_distribution_approximate_json(1e-5,0,10000,100000,1000000));
const exact=JSON.parse(water.isotope_distribution_json(0));
assert.equal(result.peaks.length,exact.length);
for(let i=0;i<exact.length;i++) {
  assert.ok(Math.abs(result.peaks[i].mass_da-exact[i].mass)<1e-8);
  assert.ok(Math.abs(result.peaks[i].relative_intensity-exact[i].abundance)<1e-10);
  assert.ok(exact[i].abundance > 0);
}
const carbon=wasm.parse_smiles('[13C]');
const carbonPeaks=JSON.parse(carbon.isotope_distribution_json(0));
assert.ok(Math.abs(carbonPeaks[0].mass - 13.00335484) < 1e-8);
carbon.free();
assert.equal(result.discarded_probability,0);
assert.ok(Math.abs(result.retained_probability-1)<1e-12);
assert.ok(Math.abs(result.mass_error_bound_da-3e-5)<1e-12);
assert.throws(()=>water.isotope_distribution_approximate_json(0.001,0,10001,100000,1000000),/browser limit/);
assert.throws(()=>water.isotope_distribution_approximate_json(0,0,100,1000,10000),/invalid/);
const tc=wasm.parse_smiles('[Tc]');
assert.throws(()=>tc.isotope_distribution_approximate_json(0.001,1e-6,100,1000,10000),/unavailable/);
water.free(); tc.free();
console.log('WASM approximate isotope contract passed');
