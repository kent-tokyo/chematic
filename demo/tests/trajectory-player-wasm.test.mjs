// Build a Node wasm-pack package with --features trajectory, then:
// CHEMATIC_WASM_NODE=/absolute/path/chematic_wasm.js node demo/tests/trajectory-player-wasm.test.mjs
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {initTrajectoryPlayer} from '../trajectory-player.js';
const wasm=createRequire(import.meta.url)(process.env.CHEMATIC_WASM_NODE);
const pdb=[
  'HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O',
  'HETATM    2  H1  HOH A   1       0.960   0.000   0.000  1.00  0.00           H',
  'HETATM    3  H2  HOH A   1      -0.240   0.930   0.000  1.00  0.00           H','END',
].join('\n');
const frames=[0,1,2].map(i=>({positions:[[i,0,0],[i+1,0,0],[i,1,0]],cell:[[10,0,0],[0,10,0],[0,0,10]],velocities:null,forces:null,time_ps:i*0.1,step:i}));
class Element {
  constructor() {this.listeners={};this.dataset={};this.files=[];this.value='0';this.textContent='';this.checked=false;this.hidden=false;this.disabled=false;}
  addEventListener(name,fn) {(this.listeners[name]??=[]).push(fn);}
  fire(name) {for(const fn of this.listeners[name]??[]) fn({target:this});}
}
const wait=()=>new Promise(resolve=>setTimeout(resolve,10));
async function setup(format, mismatched=false, reordered=false) {
  const ids=['trajectory-status','trajectory-play','trajectory-output','trajectory-load','trajectory-example','trajectory-topology','trajectory-file','trajectory-format','trajectory-angles','trajectory-order','trajectory-frame','trajectory-frame-info','trajectory-view'];
  const elements=Object.fromEntries(ids.map(id=>[id,new Element()]));
  globalThis.document={getElementById:id=>elements[id]};
  globalThis.window={addEventListener(){}};
  const pending=[];
  const model={selectedAtoms:()=>(reordered?[2,1,3]:[1,2,3]).map(serial=>({serial})),setCoordinates:coords=>(model.coords=coords),
    setFrame:index=>new Promise(resolve=>pending.push({index,resolve}))};
  const viewer={resize(){},clear(){},render(){},addModel:()=>model,setStyle(){},zoomTo(){}};
  globalThis.$3Dmol={createViewer:()=>viewer};
  globalThis.Worker=class {
    terminate(){this.terminated=true;}
    postMessage(data){queueMicrotask(()=>{
      if(this.terminated)return;
      try {
        const decoded=JSON.parse(wasm.read_trajectory_json(new Uint8Array(data.bytes),data.format,data.angles));
        this.onmessage({data:{kind:'result',frames:decoded}});
      } catch(e) {this.onmessage({data:{kind:'error'}});}
    });}
  };
  const src=mismatched ? frames.map(f=>({...f,positions:f.positions.slice(0,2)})) : frames;
  const bytes=wasm.write_trajectory(JSON.stringify(src),format);
  elements['trajectory-topology'].files=[{size:pdb.length,text:async()=>pdb}];
  elements['trajectory-file'].files=[{size:bytes.length,arrayBuffer:async()=>bytes.slice().buffer}];
  elements['trajectory-format'].value=format;
  elements['trajectory-angles'].value='cosines';
  elements['trajectory-order'].checked=true;
  initTrajectoryPlayer(key=>key,'test');
  elements['trajectory-load'].fire('click');
  await wait();
  return {elements,pending,model};
}
for(const format of ['xtc','trr','dcd']) {
  const {elements,pending,model}=await setup(format);
  assert.equal(elements['trajectory-status'].dataset.key,'trajectory.ready',format);
  assert.equal(elements['trajectory-output'].hidden,false,format);
  assert.equal(pending.shift().index,0,format);
  for (let i=0;i<frames.length;i++) for (let a=0;a<3;a++) for (let k=0;k<3;k++)
    assert.ok(Math.abs(model.coords[i][a][k]-frames[i].positions[a][k])<1e-4, `${format} frame ${i} atom ${a}`);
  // Reload an isolated controller below to exercise seeks with an in-flight frame.
}
{
  const {elements}=await setup('trr',true);
  assert.equal(elements['trajectory-status'].dataset.key,'trajectory.mismatch');
  assert.equal(elements['trajectory-output'].hidden,true);
}
{
  const {elements}=await setup('trr',false,true);
  assert.equal(elements['trajectory-status'].dataset.key,'trajectory.mismatch');
  assert.equal(elements['trajectory-output'].hidden,true);
}
{
  const {elements,pending}=await setup('trr');
  pending.shift().resolve(); await wait();
  elements['trajectory-frame'].value='1'; elements['trajectory-frame'].fire('input');
  assert.equal(pending[0].index,1);
  elements['trajectory-frame'].value='2'; elements['trajectory-frame'].fire('input');
  pending.shift().resolve(); await wait();
  assert.equal(pending[0].index,2);
  pending.shift().resolve(); await wait();
  assert.equal(elements['trajectory-frame'].value,'2');
  assert.match(elements['trajectory-frame-info'].textContent,/^3 \/ 3/);
}
console.log('Trajectory player WASM and seek checks passed');
