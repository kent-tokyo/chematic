import { readFileSync, writeFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
const [js, wasm, corpus, output] = process.argv.slice(2);
const module = await import(pathToFileURL(js).href);
module.initSync({module: readFileSync(wasm)});
const smiles = readFileSync(corpus, 'utf8').split(/\r?\n/).filter(Boolean).slice(0, 400).map(x => x.trim().split(/\s+/)[0]);
const rows = smiles.map((s, i) => { try { return {i, smiles:s, mol2:module.convert_formats(s,'smi','mol2',undefined,false,true)}; } catch(e) {return {i,smiles:s,error:String(e)};} });
writeFileSync(output, JSON.stringify(rows));
console.log(`exported ${rows.length}, errors ${rows.filter(x => x.error).length}`);
