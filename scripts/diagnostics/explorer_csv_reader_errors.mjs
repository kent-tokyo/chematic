// Exercise CSV reader setup failures through the real Explorer event handlers.
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import path from "node:path";
import { chromium } from "playwright";

const options = { headless: true };
if (process.env.EXPLORER_BROWSER_PATH) options.executablePath = process.env.EXPLORER_BROWSER_PATH;
const browser = await chromium.launch(options);
try {
  const page = await browser.newPage();
  const errors = [];
  page.on("pageerror", (error) => errors.push(String(error)));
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
  const input = page.locator("#explorer-file-input");
  const csv = Buffer.from("smiles,name\nCCO,ethanol\n");
  await page.evaluate(() => {
    File.prototype.stream = () => { throw new Error("stream open failed"); };
  });
  await input.setInputFiles({ name: "stream.csv", mimeType: "text/csv", buffer: csv });
  await page.waitForFunction(() => document.querySelector("#explorer-error")?.textContent.includes("stream open failed"), null, { timeout: 10000 });
  assert.match(await page.locator("#explorer-error").innerText(), /Failed to read CSV/);

  await page.evaluate(() => {
    document.querySelector("#explorer-error").textContent = "";
    File.prototype.stream = undefined;
    // The UTF-8 validation branch may use arrayBuffer rather than text.
    File.prototype.text = async () => { throw new Error("fallback read failed"); };
    File.prototype.arrayBuffer = async () => { throw new Error("fallback read failed"); };
  });
  await input.setInputFiles({ name: "fallback.csv", mimeType: "text/csv", buffer: csv });
  await page.waitForFunction(() => document.querySelector("#explorer-error")?.textContent.includes("fallback read failed"), null, { timeout: 10000 });
  assert.match(await page.locator("#explorer-error").innerText(), /Failed to read CSV/);
  assert.deepEqual(errors, []);
} finally {
  await browser.close();
}
console.log("Explorer CSV reader failure regression passed");
