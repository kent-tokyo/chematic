import assert from "node:assert/strict";
import { chromium, firefox, webkit } from "playwright";

const browserName = process.argv[2] ?? "chromium";
const browsers = { chromium, firefox, webkit };
assert.ok(browsers[browserName], `unknown browser: ${browserName}`);

const launch = { headless: true };
if (process.env.EXPLORER_BROWSER_PATH) launch.executablePath = process.env.EXPLORER_BROWSER_PATH;
const browser = await browsers[browserName].launch(launch);
try {
  const page = await browser.newPage();
  await page.route('**/favicon.ico', (route) => route.fulfill({ status: 204 }));
  const errors = [];
  const requests = [];
  page.on("request", (request) => requests.push(request.url()));
  page.on("pageerror", (error) => errors.push(String(error)));
  page.on("console", (message) => {
    if (message.type() === "error") errors.push(message.text());
  });

  await page.goto("http://127.0.0.1:8765/explorer/index.html?browser-smoke=1", {
    waitUntil: "networkidle",
  });
  await page.locator("#loading-overlay").waitFor({ state: "hidden" });
  assert.equal(await page.locator("html").getAttribute("data-explorer-analysis"), "worker");

  const input = page.locator("#explorer-paste-textarea");
  const status = page.locator("#explorer-status");
  const error = page.locator("#explorer-error");
  const waitStatus = (pattern) => page.waitForFunction(
    (source) => new RegExp(source).test(document.querySelector("#explorer-status")?.textContent ?? ""),
    pattern.source,
  );
  await input.fill("CCO\nC1CC\nCCN");
  await page.locator("#explorer-btn-parse-paste").click();
  await status.waitFor({ state: "visible" });
  await page.waitForFunction(() => /loaded|failed/i.test(document.querySelector("#explorer-status")?.textContent ?? ""));
  assert.match(await status.innerText(), /2 loaded, 1 failed/);
  assert.equal(await page.locator("#explorer-result-count").innerText(), "3 of 3 shown");
  assert.equal(await error.isVisible(), false);
  assert.ok(requests.some((url) => url.includes('/pkg-lite/chematic_wasm_lite_bg.wasm')));
  assert.ok(!requests.some((url) => url.includes('/pkg/chematic_wasm_bg.wasm')));
  assert.equal(await page.getByText('Not checked', { exact: true }).count(), 2);
  await page.locator('#explorer-btn-pains').click();
  await waitStatus(/PAINS check finished/);
  assert.equal(await page.getByText('Not checked', { exact: true }).count(), 0);
  assert.ok(requests.some((url) => url.includes('/pkg/chematic_wasm_bg.wasm')));

  await input.fill("   \n\t");
  await page.locator("#explorer-btn-parse-paste").click();
  await error.waitFor({ state: "visible" });
  assert.equal(await error.innerText(), "No SMILES found in the pasted text.");

  await input.fill("CCO");
  await page.locator("#explorer-btn-parse-paste").click();
  await waitStatus(/1 loaded, 0 failed/);
  assert.equal(await error.isVisible(), false);

  const largeInput = Array.from({ length: 10001 }, () => "CCO").join("\n");
  // Playwright's fill protocol transfers a large textarea value character by
  // character in some engines.  Assign it in one DOM operation so this gate
  // measures Explorer's cap/cancellation behavior rather than protocol speed.
  await input.evaluate((element, value) => {
    element.value = value;
    element.dispatchEvent(new Event("input", { bubbles: true }));
  }, largeInput);
  await page.locator("#explorer-btn-parse-paste").click();
  await page.locator("#explorer-cancel").waitFor({ state: "visible" });
  await page.locator("#explorer-cancel").click();
  await waitStatus(/cancelled; complete=false/);
  await page.locator("#explorer-cancel").waitFor({ state: "hidden" });
  assert.equal(await page.locator("#explorer-cancel").isVisible(), false);
  const cancelledCount = Number((await page.locator("#explorer-result-count").innerText()).match(/\d+/)?.[0]);
  assert.ok(cancelledCount < 10001, `cancel should stop before the input is complete: ${cancelledCount}`);
  assert.deepEqual(errors, []);
} finally {
  await browser.close();
}
console.log(`${browserName}: explorer browser smoke passed`);
