// Run after building chematic-wasm for the nodejs target.
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import vm from 'node:vm';
import * as wasm from '../pkg-node/chematic_wasm.js';

const app = await readFile(new URL('../../../demo/app.js', import.meta.url), 'utf8');
const fragment = app.slice(app.indexOf('// Canvas preview uses'), app.indexOf('function initFormatsTab()'));
const example = `example\nexample\n0 0 0 0\n2 1 0 0\n2 0 1 0\n2 0 0 1\n0 1 2 3 4 5 6 7\n`;
const events = {};
let fills = 0;
const ctx = { clearRect() {}, beginPath() {}, moveTo() {}, lineTo() {}, closePath() {}, fill() { fills++; }, stroke() {} };
const canvas = { width: 640, height: 360, getContext: () => ctx, setPointerCapture() {}, addEventListener: (k, f) => events[k] = f };
const elements = {
  'formats-surface-canvas': canvas,
  'formats-surface-status': { textContent: '' },
  'formats-surface-level': { valueAsNumber: 3.5 },
  'formats-input': { value: example },
};
const scope = { document: { getElementById: id => elements[id] }, cubeTetrahedralSurface: wasm.cube_tetrahedral_isosurface_json, t: key => key };
vm.createContext(scope);
vm.runInContext(fragment + '\ninitSurfaceInteraction(); drawFormatsSurface();', scope);
assert.ok(fills > 0, 'surface triangles are drawn');
assert.match(elements['formats-surface-status'].textContent, /triangles/);
const before = fills;
events.pointerdown({ clientX: 1, clientY: 1, pointerId: 1 });
events.pointermove({ clientX: 30, clientY: 15 });
assert.ok(fills > before, 'drag redraws the mesh');
elements['formats-surface-level'].valueAsNumber = 100;
vm.runInContext('drawFormatsSurface()', scope);
assert.equal(elements['formats-surface-status'].textContent, 'formats.surface.empty');
elements['formats-input'].value = 'bad';
vm.runInContext('drawFormatsSurface()', scope);
assert.notEqual(elements['formats-surface-status'].textContent, 'formats.surface.empty');
