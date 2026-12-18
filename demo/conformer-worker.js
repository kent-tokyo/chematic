// Keep CPU-intensive conformer generation off the Playground's UI thread.
self.onmessage = async ({ data }) => {
  try {
    const wasm = await import(`./pkg/chematic_wasm.js?v=${encodeURIComponent(data.version)}`);
    await wasm.default(`./pkg/chematic_wasm_bg.wasm?v=${encodeURIComponent(data.version)}`);
    if (typeof wasm.embed_smiles_batch_v2_json !== 'function') {
      self.postMessage({kind:'unavailable'}); return;
    }
    const config = {
      perConformer: {embedSeed:42, maxAttempts:8, embedTimeoutMs:null,
        useExpTorsions:false, useSmallRingTorsions:false, useMacrocycleTorsions:false,
        useMacrocycle14Bounds:false, includeLegacyTorsionHeuristic:false,
        stereoPolicy:'repair_and_verify', failOnUnevaluableStereo:false,
        forceFieldPolicy:'none', forceFieldMaxIterations:200,
        gateMmff94TorsionOop:false, gateMmff94StretchBend:false,
        ringTorsionPolicy:'fail_closed', totalTimeoutMs:null, enforceChirality:true},
      count:data.count, baseSeed:42, rmsdThreshold:0.5,
      useSymmetricRmsdPruning:true, ensembleTimeoutMs:null,
    };
    const payload=JSON.parse(wasm.embed_smiles_batch_v2_json(JSON.stringify([data.smiles]),JSON.stringify(config),true));
    self.postMessage({kind:'result',payload});
  } catch (error) { self.postMessage({kind:'error',message:String(error)}); }
};
