// Browser-level smoke for a wasm-pack web build of chematic-wasm-lite.
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import path from 'node:path';
import { chromium } from 'playwright';

const directory = process.argv[2];
assert.ok(directory, 'pass the wasm-pack web output directory');
const options = {headless: true};
if (process.env.EXPLORER_BROWSER_PATH) options.executablePath = process.env.EXPLORER_BROWSER_PATH;
const browser = await chromium.launch(options);
try {
  const page = await browser.newPage();
  await page.route('http://example.invalid/**', async (route) => {
    const name = new URL(route.request().url()).pathname;
    if (name === '/') return route.fulfill({contentType: 'text/html', body: '<!doctype html><title>Lite WASM smoke</title>'});
    if (!['/chematic_wasm_lite.js', '/chematic_wasm_lite_bg.wasm'].includes(name)) return route.fulfill({status: 404});
    const body = await readFile(path.join(directory, name.slice(1)));
    await route.fulfill({body, contentType: name.endsWith('.wasm') ? 'application/wasm' : 'text/javascript'});
  });
  await page.goto('http://example.invalid/');
  const result = await page.evaluate(async () => {
    const lite = await import('/chematic_wasm_lite.js');
    await lite.default();
    const mol = lite.parseSmiles('CCO');
    const set = new lite.SmartsSet(['O', 'N']);
    try {
      let exhausted = false;
      try { mol.hasSubstructureWithBudget('C', 0); } catch (error) { exhausted = String(error).includes('budget exhausted'); }
      return {descriptors: JSON.parse(mol.searchDescriptorsJson()),
        matches: [...set.matchesWithBudget(mol, 1000000)], exhausted,
        similarity: lite.tanimotoSmiles('CCO', 'CCO')};
    } finally { set.free(); mol.free(); }
  });
  assert.deepEqual(result.matches, [0]);
  assert.equal(result.exhausted, true);
  assert.equal(result.similarity, 1);
  assert.ok(Number.isFinite(result.descriptors.qed));
  assert.equal(typeof result.descriptors.lipinskiPasses, 'boolean');
  assert.equal('painsPasses' in result.descriptors, false);
} finally { await browser.close(); }
console.log('Lite WebAssembly search smoke passed in Chromium');
