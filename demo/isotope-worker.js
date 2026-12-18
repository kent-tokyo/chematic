// Run bounded isotope enumeration away from the UI thread.
self.onmessage = async ({data}) => {
  let mol;
  try {
    const wasm = await import(`./pkg/chematic_wasm.js?v=${encodeURIComponent(data.version)}`);
    await wasm.default(`./pkg/chematic_wasm_bg.wasm?v=${encodeURIComponent(data.version)}`);
    mol = wasm.parse_smiles(data.smiles);
    if (typeof mol.isotope_distribution_json !== 'function') {
      self.postMessage({kind:'unavailable'}); return;
    }
    const peaks = JSON.parse(mol.isotope_distribution_json(data.resolution));
    self.postMessage({kind:'result',peaks});
  } catch (error) {
    const message = String(error);
    const kind = message.includes('UnsupportedElement') ? 'unsupported'
      : message.includes('UnknownIsotope') ? 'unknownIsotope'
      : message.includes('PeakLimitExceeded') ? 'limit' : 'error';
    self.postMessage({kind});
  }
  finally { mol?.free(); }
};
