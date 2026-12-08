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
  'formats-surface-download': { disabled: true },
  'formats-surface-signed': { checked: false },
  'formats-surface-status': { textContent: '' },
  'formats-surface-level': { valueAsNumber: 3.5 },
  'formats-input': { value: example },
};
const scope = { document: { getElementById: id => elements[id] }, cubeTetrahedralSurface: wasm.cube_tetrahedral_isosurface_json, t: key => key };
vm.createContext(scope);
vm.runInContext(fragment + '\ninitSurfaceInteraction(); drawFormatsSurface();', scope);
assert.ok(fills > 0, 'surface triangles are drawn');
assert.match(elements['formats-surface-status'].textContent, /triangles/);
assert.equal(elements['formats-surface-download'].disabled, false);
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

// Two signs produce two colored mesh groups, exported in native coordinates.
elements['formats-input'].value = example.replace('0 1 2 3 4 5 6 7', '-4 -3 -2 -1 1 2 3 4');
elements['formats-surface-signed'].checked = true;
elements['formats-surface-level'].valueAsNumber = 1.5;
vm.runInContext('drawFormatsSurface()', scope);
assert.equal(vm.runInContext('new Set(surfaceMesh.colors).size', scope), 2);
assert.equal(elements['formats-surface-download'].disabled, false);
assert.equal(vm.runInContext('surfaceMesh.triangles.length', scope) > 0, true);

// Slice reads the actual Cube parser's third-axis-fastest values.
let pixels;
const sliceCtx = {
  clearRect() {},
  createImageData: (w, h) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  putImageData: image => { pixels = image.data; },
};
elements['formats-slice-canvas'] = { width: 320, height: 320, getContext: () => sliceCtx };
elements['formats-slice-status'] = { textContent: '' };
elements['formats-slice-axis'] = { value: '0' };
elements['formats-slice-index'] = { valueAsNumber: 0 };
scope.formatsMode = 'cube'; scope.cubeGridJson = wasm.cube_grid_json;
vm.runInContext('drawFormatsSlice()', scope);
assert.equal(elements['formats-slice-status'].textContent, 'min -4, max -1');
assert.deepEqual(Array.from(pixels.slice(0, 4)), [0, 80, 255, 255]);
elements['formats-slice-index'].valueAsNumber = 2;
vm.runInContext('drawFormatsSlice()', scope);
assert.match(elements['formats-slice-status'].textContent, /formats.slice.invalid/);

let exported;
scope.Blob = Blob;
scope.URL = { createObjectURL: blob => { exported = blob; return 'blob:test'; }, revokeObjectURL() {} };
scope.setTimeout = fn => fn();
scope.document.createElement = () => ({ click() {} });
vm.runInContext('downloadFormatsSurface()', scope);
const obj = await exported.text();
assert.match(obj, /^# Coordinates in bohr/m);
assert.match(obj, /^v /m);
assert.match(obj, /^f [1-9]/m);
