// Run bounded isotope enumeration away from the UI thread.
self.onmessage = async ({data}) => {
  let mol;
  try {
    const wasm = await import(`./pkg/chematic_wasm.js?v=${encodeURIComponent(data.version)}`);
    await wasm.default(`./pkg/chematic_wasm_bg.wasm?v=${encodeURIComponent(data.version)}`);
    mol = wasm.parse_smiles(data.smiles);
    const nubase = data.massSource === 'nubase2020';
    const method = data.mode === 'approximate'
      ? (nubase ? 'isotope_distribution_approximate_nubase2020_json' : 'isotope_distribution_approximate_json')
      : (nubase ? 'isotope_distribution_nubase2020_json' : 'isotope_distribution_json');
    if (typeof mol[method] !== 'function') {
      self.postMessage({kind:'unavailable'}); return;
    }
    if (data.mode === 'approximate') {
      const result = JSON.parse(mol[method](data.resolution, 1e-6, 10000, 100000, 5000000));
      const peaks = result.peaks.map(p => ({mass:p.mass_da, abundance:p.relative_intensity}));
      self.postMessage({kind:'result',peaks,approximation:{discarded:result.discarded_probability,bound:result.mass_error_bound_da}});
    } else {
      const peaks = JSON.parse(mol[method](data.resolution));
      self.postMessage({kind:'result',peaks});
    }
  } catch (error) {
    const message = String(error);
    const kind = message.includes('UnknownIsotope') ? 'unknownIsotope'
      : message.includes('UnsupportedElement') || message.includes('isotope data unavailable') ? 'unsupported'
      : /PeakLimitExceeded|resource limit|budget/i.test(message) ? 'limit' : 'error';
    self.postMessage({kind});
  }
  finally { mol?.free(); }
};
