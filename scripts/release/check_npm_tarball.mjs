#!/usr/bin/env node
/**
 * Check an unpacked npm tarball: name, version, entry files present and
 * declared, and the gzip size of the .wasm (printed as JSON).
 *
 *   node check_npm_tarball.mjs <dir> <expected-name> <expected-version> <module-stem>
 */
import { readFileSync, existsSync, statSync } from "node:fs";
import { gzipSync } from "node:zlib";
import { join } from "node:path";

const [dir, name, version, stem] = process.argv.slice(2);
if (!stem) {
  console.error("usage: check_npm_tarball.mjs <dir> <name> <version> <module-stem>");
  process.exit(2);
}
const pkg = JSON.parse(readFileSync(join(dir, "package.json"), "utf8"));
const problems = [];
if (pkg.name !== name) problems.push(`name ${pkg.name} != ${name}`);
if (pkg.version !== version) problems.push(`version ${pkg.version} != ${version}`);
const required = [`${stem}.js`, `${stem}.d.ts`, `${stem}_bg.wasm`];
for (const file of required) {
  if (!existsSync(join(dir, file))) problems.push(`missing ${file}`);
}
const entry = pkg.module || pkg.main;
if (entry !== `${stem}.js`) problems.push(`entry ${entry} != ${stem}.js`);
if (pkg.types !== `${stem}.d.ts`) problems.push(`types ${pkg.types} != ${stem}.d.ts`);
for (const file of ["LICENSE-MIT", "LICENSE-APACHE", "README.md"]) {
  if (!existsSync(join(dir, file))) console.error(`note: ${file} not in tarball`);
}
const wasm = join(dir, `${stem}_bg.wasm`);
const report = {
  name: pkg.name,
  version: pkg.version,
  license: pkg.license ?? null,
  wasm_bytes: existsSync(wasm) ? statSync(wasm).size : null,
  wasm_gzip_bytes: existsSync(wasm) ? gzipSync(readFileSync(wasm), { level: 9 }).length : null,
  problems,
};
console.log(JSON.stringify(report, null, 2));
if (problems.length) process.exit(1);
