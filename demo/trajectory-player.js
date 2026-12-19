export function pdbSerials(text) {
    const lines=text.split(/\r?\n/), models=lines.filter(line=>line.startsWith('MODEL '));
    if (models.length>1) return null;
    const atoms=lines.filter(line=>/^(ATOM  |HETATM)/.test(line));
    const ids=[];
    for (const line of atoms) {
      if (line.length<54 || (line[16] && line[16]!==' ')) return null;
      const raw=line.slice(6,11).trim(); if (!/^\d+$/.test(raw)) return null;
      ids.push(Number(raw));
    }
    return ids.length>0 && ids.length<=1000 && new Set(ids).size===ids.length ? ids : null;
}

// XTC/TRR/DCD player. PDB/trajectory atom correspondence is caller-supplied;
// count and PDB parser order checks cannot prove that correspondence.
export function initTrajectoryPlayer(t, version) {
  const el = id => document.getElementById(id);
  let worker = null, viewer = null, model = null, frames = null, timer = null, busy = false, generation = 0, requestedFrame = null;
  const samplePdb = [
    'HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O',
    'HETATM    2  H1  HOH A   1       0.960   0.000   0.000  1.00  0.00           H',
    'HETATM    3  H2  HOH A   1      -0.240   0.930   0.000  1.00  0.00           H',
    'END',
  ].join('\n');
  const status = (key, detail='') => {
    const item=el('trajectory-status'); item.dataset.key=key; item.dataset.detail=detail;
    item.textContent=key ? `${t(key)}${detail}` : '';
  };
  const refresh = () => {
    const item=el('trajectory-status');
    if (item.dataset.key) item.textContent=`${t(item.dataset.key)}${item.dataset.detail||''}`;
    el('trajectory-play').textContent=t(timer ? 'trajectory.pause' : 'trajectory.play');
  };
  const stop = () => { if (timer) clearInterval(timer); timer=null; refresh(); };
  const reset = () => {
    generation++;
    if (worker) worker.terminate(); worker=null; stop(); frames=null; model=null; requestedFrame=null;
    if (viewer) {viewer.clear();viewer.render();}
    el('trajectory-output').hidden=true; el('trajectory-load').disabled=false; el('trajectory-example').disabled=false;
    status('');
  };
  async function showFrame(i) {
    if (!frames || !model) return;
    requestedFrame=i;
    if (busy) return;
    busy=true;
    try {
      while (requestedFrame !== null && frames && model) {
        const next=requestedFrame, activeFrames=frames, activeModel=model;
        requestedFrame=null;
        await activeModel.setFrame(next);
        if (frames!==activeFrames || model!==activeModel) continue;
        // A newer seek supersedes the completed one.
        if (requestedFrame !== null) continue;
        viewer.render();
        el('trajectory-frame').value=String(next);
        const frame=activeFrames[next];
        const time=Number.isFinite(frame.time_ps) ? ` · ${frame.time_ps.toFixed(3)} ps` : '';
        el('trajectory-frame-info').textContent=`${next+1} / ${activeFrames.length}${time}`;
      }
    } catch (_) {
      stop(); status('trajectory.failure');
    } finally { busy=false; }
  }
  function render(pdb, serials, decoded, example) {
    if (!globalThis.$3Dmol) {status('trajectory.viewer'); return;}
    if (decoded.some(f=>f.positions.length!==serials.length)) {status('trajectory.mismatch');return;}
    el('trajectory-output').hidden=false;
    if (!viewer) viewer=$3Dmol.createViewer(el('trajectory-view'),{backgroundColor:'#080a0f'});
    viewer.resize(); viewer.clear();
    const candidate=viewer.addModel(pdb,'pdb',{keepH:true,altLoc:'*'});
    const parsed=candidate.selectedAtoms({});
    if (parsed.length!==serials.length || parsed.some((a,i)=>Number(a.serial)!==serials[i])) {
      viewer.clear(); viewer.render(); el('trajectory-output').hidden=true; status('trajectory.mismatch');return;
    }
    const loaded=candidate.setCoordinates(decoded.map(f=>f.positions),'array');
    if (!loaded?.length || loaded.length!==decoded.length) {
      viewer.clear(); viewer.render(); el('trajectory-output').hidden=true; status('trajectory.failure');return;
    }
    model=candidate; frames=decoded;
    viewer.setStyle({},{stick:{colorscheme:'Jmol',radius:0.13},sphere:{colorscheme:'Jmol',scale:0.3}});
    viewer.zoomTo(); viewer.render();
    el('trajectory-frame').max=String(frames.length-1); el('trajectory-frame').value='0';
    status(example ? 'trajectory.sample_ready' : 'trajectory.ready', ` ${frames.length}`); showFrame(0);
  }
  async function load(example) {
    reset();
    const request = generation;
    if (!globalThis.$3Dmol) {status('trajectory.viewer');return;}
    const topology=el('trajectory-topology').files[0], trajectory=el('trajectory-file').files[0];
    if (!example && (!topology || !trajectory || !el('trajectory-order').checked)) {status('trajectory.need_files');return;}
    if (!example && (topology.size>2_000_000 || trajectory.size>4_000_000)) {status('trajectory.limit');return;}
    el('trajectory-load').disabled=true; el('trajectory-example').disabled=true; status('trajectory.loading');
    let pdb, bytes;
    try { pdb=example ? samplePdb : await topology.text(); bytes=example ? null : await trajectory.arrayBuffer(); }
    catch (_) {el('trajectory-load').disabled=false; el('trajectory-example').disabled=false; status('trajectory.failure');return;}
    if (request !== generation) return;
    const serials=pdbSerials(pdb);
    if (!serials) {el('trajectory-load').disabled=false; el('trajectory-example').disabled=false;status('trajectory.invalid_pdb');return;}
    const current=new Worker('./trajectory-worker.js',{type:'module'}); worker=current;
    current.onmessage=({data})=>{
      if (worker!==current) return;
      current.terminate(); worker=null; el('trajectory-load').disabled=false;el('trajectory-example').disabled=false;
      if (data.kind!=='result') {status(({unavailable:'trajectory.unavailable',limit:'trajectory.limit'})[data.kind]||'trajectory.failure');return;}
      try {render(pdb,serials,data.frames,example);} catch (_) {el('trajectory-output').hidden=true;status('trajectory.failure');}
    };
    current.onerror=()=>{if(worker===current){current.terminate();worker=null;el('trajectory-load').disabled=false;el('trajectory-example').disabled=false;status('trajectory.failure');}};
    current.postMessage({example,bytes,format:el('trajectory-format').value,angles:el('trajectory-angles').value,version});
  }
  el('trajectory-load').addEventListener('click',()=>load(false));
  el('trajectory-example').addEventListener('click',()=>load(true));
  el('trajectory-play').addEventListener('click',()=>{
    if (!frames) return;
    if(timer) {stop();return;}
    timer=setInterval(()=>{if(frames) showFrame((Number(el('trajectory-frame').value)+1)%frames.length);},250);
    refresh();
  });
  el('trajectory-frame').addEventListener('input',e=>{stop();showFrame(Number(e.target.value));});
  for(const id of ['trajectory-topology','trajectory-file','trajectory-format','trajectory-angles','trajectory-order']) el(id).addEventListener('change',reset);
  window.addEventListener('resize',()=>{if(viewer && frames && !el('trajectory-output').hidden){viewer.resize();viewer.render();}});
  refresh();
  return {refresh,reset};
}
