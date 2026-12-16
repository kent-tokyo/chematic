#!/usr/bin/env node
/** Verify a packed web-target @kent-tokyo/chematic-lite package (Node byte init). */

import { readFile } from "node:fs/promises";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const packageDir = process.argv[2];
if (!packageDir || process.argv.length !== 3) {
  console.error("usage: node scripts/release/smoke_npm_lite_package.mjs <installed-package-directory>");
  process.exit(2);
}

const directory = resolve(packageDir);
const lite = await import(pathToFileURL(resolve(directory, "chematic_wasm_lite.js")).href);
await lite.default({ module_or_path: await readFile(resolve(directory, "chematic_wasm_lite_bg.wasm")) });

const aspirin = lite.parseSmiles("CC(=O)Oc1ccccc1C(=O)O");
const result = {
  formula: aspirin.formula(),
  atoms: aspirin.numAtoms(),
  acid: aspirin.hasSubstructure("[CX3](=O)[OX2H1]"),
  svg: aspirin.toSvg().startsWith("<"),
  selfTanimoto: lite.tanimoto(aspirin.ecfp4(), aspirin.ecfp4()),
};
aspirin.free();

if (result.formula !== "C9H8O4" || result.atoms !== 13 || !result.acid || !result.svg || result.selfTanimoto !== 1) {
  throw new Error(`unexpected aspirin result: ${JSON.stringify(result)}`);
}
console.log(JSON.stringify(result));
