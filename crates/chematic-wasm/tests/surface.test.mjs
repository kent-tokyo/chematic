import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';

const require = createRequire(import.meta.url);
const wasm = require(process.env.CHEMATIC_WASM_MODULE ?? fileURLToPath(new URL('../pkg-node/chematic_wasm.js', import.meta.url)));
const cube = `fixture\nplane\n0 0 0 0\n2 1 0 0\n2 0 1 0\n2 0 0 1\n0 0 0 0 1 1 1 1\n`;
const mesh = JSON.parse(wasm.cube_isosurface_json(cube, 0.5, 100));
assert.equal(mesh.units, 'bohr');
assert.equal(mesh.vertices.length, 4);
assert.equal(mesh.triangles.length, 2);
assert.ok(mesh.vertices.every(p => Math.abs(p[0] - 0.5) < 1e-12));
assert.throws(() => wasm.cube_isosurface_json(cube, 0, 100), /AmbiguousCell/);
assert.ok(Array.isArray(JSON.parse(wasm.cube_tetrahedral_isosurface_json(cube, 0, 100)).triangles));
assert.throws(() => wasm.cube_isosurface_json(cube, 0.5, 0), /TriangleLimit/);
const mapped = JSON.parse(wasm.cube_sample_points_json(cube, JSON.stringify(mesh.vertices)));
assert.deepEqual(mapped, Array(mesh.vertices.length).fill(0.5));
assert.throws(() => wasm.cube_sample_points_json(cube, JSON.stringify([[2, 0, 0]])), /OutsideGrid/);
assert.throws(() => wasm.cube_sample_points_json(cube, '[1]'), /invalid points JSON/);
