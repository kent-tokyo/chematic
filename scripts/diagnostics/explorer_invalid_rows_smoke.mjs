// Exercise missing-SMILES reporting through the real Worker protocol with mock chemistry.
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
    if (pathname === '/pkg/chematic_wasm_bg.wasm') return route.fulfill({body: 'mock'});
    const file = pathname === '/pkg/chematic_wasm.js'
      ? 'scripts/diagnostics/fixtures/explorer_mock_wasm.js' : path.join('demo', pathname);
    try {
      const body = await readFile(file);
      const contentType = file.endsWith('.js') ? 'text/javascript'
        : file.endsWith('.css') ? 'text/css' : file.endsWith('.html') ? 'text/html' : 'text/plain';
      await route.fulfill({body, contentType});
    } catch { await route.fulfill({status: 404}); }
  });
  await page.goto('http://example.invalid/explorer/index.html');
  await page.locator('#loading-overlay').waitFor({state: 'hidden'});
  await page.locator('#explorer-file-input').setInputFiles({
    name: 'input.csv', mimeType: 'text/csv', buffer: Buffer.from('smiles,name\n,missing\nCC,valid\n'),
  });
  await page.waitForFunction(() => /1 loaded, 1 failed/.test(document.querySelector('#explorer-status')?.textContent ?? ''));
  assert.equal(await page.locator('#explorer-result-count').innerText(), '2 of 2 shown');
  assert.match(await page.locator('body').innerText(), /Missing SMILES in CSV row/);
} finally {
  await browser.close();
}
console.log('Explorer invalid CSV row regression passed (mock chemistry)');
