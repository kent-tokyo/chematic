// Exercises operation ownership in a real browser with mock chemistry. This is
// a UI/Worker race regression, not a test of WASM or chemical correctness.
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import path from "node:path";
import { chromium } from "playwright";

const options = { headless: true };
if (process.env.EXPLORER_BROWSER_PATH) options.executablePath = process.env.EXPLORER_BROWSER_PATH;
const browser = await chromium.launch(options);
try {
  const page = await browser.newPage();
  await page.route("http://example.invalid/**", async (route) => {
    const pathname = new URL(route.request().url()).pathname;
    if (["/pkg/chematic_wasm_bg.wasm", "/pkg-lite/chematic_wasm_lite_bg.wasm"].includes(pathname)) return route.fulfill({ body: "mock" });
    const file = ["/pkg/chematic_wasm.js", "/pkg-lite/chematic_wasm_lite.js"].includes(pathname)
      ? "scripts/diagnostics/fixtures/explorer_mock_wasm.js"
      : path.join("demo", pathname);
    try {
      const body = await readFile(file);
      const contentType = file.endsWith(".js") ? "text/javascript"
        : file.endsWith(".css") ? "text/css" : file.endsWith(".html") ? "text/html" : "text/plain";
      await route.fulfill({ body, contentType });
    } catch {
      await route.fulfill({ status: 404, body: "not found" });
    }
  });
  await page.goto("http://example.invalid/explorer/index.html");
  await page.locator("#loading-overlay").waitFor({ state: "hidden" });
  await page.locator("#explorer-paste-textarea").fill(Array(300).fill("C").join("\n"));
  await page.locator("#explorer-btn-parse-paste").click();
  await page.waitForFunction(() => /300 loaded/.test(document.querySelector("#explorer-status").textContent));
  // Run both clicks in one task so similarity yields before the replacement
  // Worker import completes. The mock delays the SLOW input for 1 second.
  await page.evaluate(() => {
    document.querySelector("#explorer-reference-smiles").value = "C";
    document.querySelector("#explorer-btn-similarity").click();
    document.querySelector("#explorer-paste-textarea").value = "SLOW";
    document.querySelector("#explorer-btn-parse-paste").click();
  });
  await page.waitForTimeout(100);
  assert.equal(await page.locator("#explorer-cancel").isVisible(), true);
  await page.waitForFunction(() => /1 loaded/.test(document.querySelector("#explorer-status").textContent));
  assert.equal(await page.locator("#explorer-cancel").isVisible(), false);
  await page.locator("#explorer-tbody tr").first().click();
  assert.equal(await page.locator("#explorer-detail").isVisible(), true);
  await page.locator("#explorer-reference-smiles").fill("C");
  await page.locator("#explorer-btn-similarity").click();
  await page.waitForFunction(() => /Similarity search complete/.test(document.querySelector("#explorer-status").textContent));
  await page.locator("#explorer-filter-similarity-min").fill("0.5");
  await page.locator("#explorer-paste-textarea").fill("CCO");
  await page.locator("#explorer-btn-parse-paste").click();
  await page.waitForFunction(() => /1 loaded/.test(document.querySelector("#explorer-status").textContent));
  assert.equal(await page.locator("#explorer-detail").isVisible(), false);
  assert.equal(await page.locator("#explorer-filter-similarity-min").inputValue(), "");
  assert.equal(await page.locator("#explorer-filter-similarity-row").isVisible(), false);
  assert.equal(await page.locator("#explorer-tbody tr").count(), 1);

  await page.locator("#explorer-file-input").setInputFiles({
    name: "unknown.csv", mimeType: "text/csv", buffer: Buffer.from("structure_value,label\nC,old\n"),
  });
  await page.locator("#explorer-column-picker").waitFor({state: "visible"});
  await page.locator("#explorer-paste-textarea").fill("CCO");
  await page.locator("#explorer-btn-parse-paste").click();
  await page.waitForFunction(() => /1 loaded/.test(document.querySelector("#explorer-status").textContent));
  assert.equal(await page.locator("#explorer-column-picker").isVisible(), false);
  // Even a programmatic click on the old picker cannot restore stale rows.
  await page.evaluate(() => document.querySelector("#explorer-column-picker-confirm").click());
  assert.equal(await page.locator("#explorer-tbody tr").count(), 1);

  // A recognized but header-only CSV starts a new empty import. The old
  // rendered row must not remain visible after the state has been cleared.
  await page.locator("#explorer-file-input").setInputFiles({
    name: "empty.csv", mimeType: "text/csv", buffer: Buffer.from("smiles,name\n"),
  });
  await page.waitForFunction(() => document.querySelector("#explorer-error")?.textContent.includes("Empty CSV file"));
  assert.equal(await page.locator("#explorer-tbody tr").count(), 0);
} finally {
  await browser.close();
}
console.log("Explorer similarity ownership race passed (mock chemistry)");
