// Decode a bounded file off the UI thread. Positions are Å.
self.onmessage = async ({data}) => {
  try {
    const wasm = await import(`./pkg/chematic_wasm.js?v=${encodeURIComponent(data.version)}`);
    await wasm.default(`./pkg/chematic_wasm_bg.wasm?v=${encodeURIComponent(data.version)}`);
    if (typeof wasm.read_trajectory_json !== 'function' || typeof wasm.write_trajectory !== 'function') {
      self.postMessage({kind:'unavailable'}); return;
    }
    let bytes = data.bytes, format = data.format;
    if (data.example) {
      const frames = [0,1,2,3,4,5].map(i => ({
        positions:[[0,0,0],[0.96,0,0],[-0.24,0.93+0.10*Math.sin(i),0.10*Math.sin(i)]],
        cell:null, velocities:null, forces:null, time_ps:i*0.1, step:i,
      }));
      bytes = wasm.write_trajectory(JSON.stringify(frames),'trr'); format='trr';
    }
    const frames = JSON.parse(wasm.read_trajectory_json(new Uint8Array(bytes),format,data.angles));
    if (!Array.isArray(frames) || frames.length === 0 || frames.length > 200) { self.postMessage({kind:'limit'}); return; }
    const atoms = frames[0].positions?.length;
    if (!atoms || atoms > 1000 || atoms*frames.length > 100_000) { self.postMessage({kind:'limit'}); return; }
    if (!frames.every(f => f.positions?.length===atoms && f.positions.every(p=>p.length===3 && p.every(Number.isFinite)))) {
      self.postMessage({kind:'error'}); return;
    }
    self.postMessage({kind:'result',frames});
  } catch (_) { self.postMessage({kind:'error'}); }
};
