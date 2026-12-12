// Checks both streamed and fallback CSV reads. Chemistry is only needed to
// initialize Explorer and is not the subject of this regression.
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
    const file = pathname.startsWith("/pkg/") && process.env.EXPLORER_TEST_PKG
      ? path.join(process.env.EXPLORER_TEST_PKG, pathname.slice(5))
      : path.join("demo", pathname);
    try {
      const body = await readFile(file);
      const type = file.endsWith(".js") ? "text/javascript"
        : file.endsWith(".css") ? "text/css" : file.endsWith(".html") ? "text/html"
          : file.endsWith(".wasm") ? "application/wasm" : "text/plain";
      await route.fulfill({ body, contentType: type });
    } catch {
      await route.fulfill({ status: 404, body: "not found" });
    }
  });
  await page.goto("http://example.invalid/explorer/index.html");
  await page.locator("#loading-overlay").waitFor({ state: "hidden" });

  const file = page.locator("#explorer-file-input");
  const error = page.locator("#explorer-error");
  const picker = page.locator("#explorer-column-picker");
  // The bad byte must occur after the header's first stream chunk; otherwise
  // the streaming decoder rejects it before entering the manual-picker path.
  const bytes = Buffer.concat([
    Buffer.from("molecule,name\nCCO," + "a".repeat(8 * 1024 * 1024)),
    Buffer.from([0xff, 0x0a]),
  ]);
  await file.setInputFiles({ name: "invalid.csv", mimeType: "text/csv", buffer: bytes });
  await error.waitFor({ state: "visible", timeout: 10000 });
  assert.match(await error.innerText(), /Failed to read CSV/);
  assert.equal(await picker.isVisible(), false);

  // Disable File.stream to exercise the fallback for older browsers.
  await page.evaluate(() => {
    File.prototype.stream = undefined;
    document.querySelector("#explorer-error").textContent = "";
  });
  await file.setInputFiles({ name: "legacy-invalid.csv", mimeType: "text/csv", buffer: Buffer.from([0x73, 0x6d, 0x69, 0x6c, 0x65, 0x73, 0x0a, 0xff]) });
  await page.waitForFunction(() => document.querySelector("#explorer-error")?.textContent.includes("Failed to read CSV"));
  assert.equal(await picker.isVisible(), false);
  await file.setInputFiles({ name: "legacy-valid.csv", mimeType: "text/csv", buffer: Buffer.from("molecule,name\nCCO,ethanol\n") });
  await picker.waitFor({ state: "visible" });
} finally {
  await browser.close();
}
console.log("Explorer CSV UTF-8 fallback regression passed");
