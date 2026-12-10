import fs from 'fs';
const bytes = fs.readFileSync(process.argv[2]);
const mod = await WebAssembly.compile(bytes);
// wasm-bindgen placeholders pulled in by dependencies are never called here.
console.error('imports', WebAssembly.Module.imports(mod).map(i=>i.module+'.'+i.name).join(','));
const {exports:e} = await WebAssembly.instantiate(mod, Object.fromEntries(WebAssembly.Module.imports(mod).map(i=>[i.module,new Proxy({},{get:()=>()=>0})])));
const lines = fs.readFileSync(process.argv[3],'utf8').trim().split('\n');
const enc=new TextEncoder(), dec=new TextDecoder();
for (const s of lines) {
  const b=enc.encode(s); new Uint8Array(e.memory.buffer, e.buf(), b.length).set(b);
  let out; try { const n=e.run(b.length); out=dec.decode(new Uint8Array(e.memory.buffer,e.buf(),n)); } catch(x){ out='TRAP '+x.message; }
  console.log(s+'\t'+out);
}
