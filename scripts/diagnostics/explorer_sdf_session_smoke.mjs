// Tests the real Worker message protocol with a mock WASM module. This does
// not assess SDF parsing or chemical correctness.
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import path from 'node:path';
import { chromium } from 'playwright';

const options = {headless: true};
if (process.env.EXPLORER_BROWSER_PATH) options.executablePath = process.env.EXPLORER_BROWSER_PATH;
const browser = await chromium.launch(options);
try {
  const page = await browser.newPage();
  await page.route('http://example.invalid/**', async (route) => {
    const pathname = new URL(route.request().url()).pathname;
    if (['/pkg/chematic_wasm_bg.wasm', '/pkg-lite/chematic_wasm_lite_bg.wasm'].includes(pathname)) return route.fulfill({body: 'mock'});
    if (pathname === '/test.html') return route.fulfill({contentType: 'text/html', body: '<!doctype html><title>Worker session</title>'});
    const file = ['/pkg/chematic_wasm.js', '/pkg-lite/chematic_wasm_lite.js'].includes(pathname)
      ? 'scripts/diagnostics/fixtures/sdf_session_mock.js' : path.join('demo', pathname);
    try { return route.fulfill({contentType: 'text/javascript', body: await readFile(file)}); }
    catch { return route.fulfill({status: 404}); }
  });
  await page.goto('http://example.invalid/test.html');
  const result = await page.evaluate(async () => {
    const worker = new Worker('/explorer/worker.js', {type: 'module'});
    let next = 0;
    const pending = new Map();
    worker.onmessage = ({data}) => { pending.get(data.requestId)?.(data); pending.delete(data.requestId); };
    const request = (type, data = {}) => new Promise((resolve) => {
      const requestId = ++next;
      pending.set(requestId, resolve);
      worker.postMessage({type, requestId, ...data});
    });
    try {
      const init = await request('init');
      await request('sdf-open', {session: 1, sdf: 'first'});
      const first = await request('sdf-batch', {session: 1, offset: 0, batchSize: 1});
      await request('sdf-open', {session: 2, sdf: 'second'});
      await request('sdf-close', {session: 1});
      const second = await request('sdf-batch', {session: 2, offset: 1, batchSize: 2});
      const stale = await request('sdf-batch', {session: 1, offset: 0, batchSize: 1});
      await request('sdf-close', {session: 2});
      const closed = await request('sdf-batch', {session: 2, offset: 0, batchSize: 1});
      const legacy = await request('sdf-batch', {sdf: 'legacy', offset: 0, batchSize: 1});
      return {init, first, second, stale, closed, legacy};
    } finally { worker.terminate(); }
  });
  assert.equal(result.init.type, 'ready');
  assert.deepEqual(result.first.batch, {input: 'first', offset: 0, batchSize: 1});
  assert.deepEqual(result.second.batch, {input: 'second', offset: 1, batchSize: 2});
  assert.equal(result.stale.type, 'error');
  assert.equal(result.closed.type, 'error');
  assert.equal(result.legacy.batch.input, 'legacy');
} finally { await browser.close(); }
console.log('Explorer SDF Worker session protocol passed (mock WASM)');
