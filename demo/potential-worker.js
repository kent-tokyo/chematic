// Coordinates, strict partial charges and the point-charge grid are computed
// in one worker so the atom order stays aligned and the UI stays responsive.
self.onmessage = async ({data}) => {
  let mol, withH;
  try {
    const wasm = await import(`./pkg/chematic_wasm.js?v=${encodeURIComponent(data.version)}`);
    await wasm.default(`./pkg/chematic_wasm_bg.wasm?v=${encodeURIComponent(data.version)}`);
    if (typeof wasm.point_charge_potential_grid_json !== 'function' || typeof wasm.gasteiger_charges_checked_json !== 'function') {
      self.postMessage({kind:'unavailable'}); return;
    }
    mol = wasm.parse_smiles(data.smiles);
    withH = wasm.add_hydrogens(mol);
    const n = withH.atom_count();
    if (n === 0 || n > 256) { self.postMessage({kind:'limit'}); return; }
    const chargeResult = JSON.parse(wasm.gasteiger_charges_checked_json(withH));
    if (!chargeResult.ok || chargeResult.charges.length !== n) { self.postMessage({kind:'unsupported'}); return; }
    const coords = JSON.parse(wasm.generate_3d_coords_json(withH));
    if (coords.length !== n || !coords.every(p => p.length === 3 && p.every(Number.isFinite))) { self.postMessage({kind:'error'}); return; }
    const low = [0,1,2].map(k => Math.min(...coords.map(p => p[k])));
    const high = [0,1,2].map(k => Math.max(...coords.map(p => p[k])));
    const cx = (low[0]+high[0])/2, cy = (low[1]+high[1])/2, cz = (low[2]+high[2])/2;
    const half = Math.max(high[0]-low[0],high[1]-low[1])/2+2;
    const shape = [81,81,1], step = 2*half/80;
    const sites = coords.map((position,i) => ({position,charge_e:chargeResult.charges[i]}));
    const request = {sites,origin:[cx-half,cy-half,cz+data.offset],axes:[[step,0,0],[0,step,0],[0,0,1]],shape,epsilon_r:1};
    const grid = JSON.parse(wasm.point_charge_potential_grid_json(JSON.stringify(request)));
    self.postMessage({kind:'result',grid,coords});
  } catch(error) {
    self.postMessage({kind:String(error).includes('CoincidentPoint') ? 'singular' : 'error'});
  } finally { withH?.free(); mol?.free(); }
};
