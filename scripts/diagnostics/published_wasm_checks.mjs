// Deterministic checks of a published @kent-tokyo/chematic package, shared by
// the Node reference run and the Safari page of safari_published_wasm.py.
// `w` is the initialised module namespace. Results must be identical across
// engines: everything is computed inside WebAssembly.

async function sha256(text) {
  const bytes = new TextEncoder().encode(text);
  const digest = await crypto.subtle.digest('SHA-256', bytes);
  return [...new Uint8Array(digest)].map((b) => b.toString(16).padStart(2, '0')).join('');
}

export async function runChecks(w) {
  const out = {};
  const benzene = w.parse_smiles('c1ccccc1');
  out.benzene = {
    atoms: benzene.atom_count(),
    formula: benzene.formula(),
    canonical: benzene.canonical_smiles(),
    weight: benzene.molecular_weight(),
  };
  benzene.free();
  out.canonical_batch = w.canonicalize_smiles_batch_json(
    ['OCC', 'C1=CC=CC=C1O', 'N[C@@H](C)C(=O)O', 'F/C=C/F', 'not a smiles'].join('\n'),
    '\n',
  );
  out.caffeine_inchikey = w.inchikey_from_smiles('Cn1cnc2c1c(=O)n(C)c(=O)n2C');
  const aspirin = w.parse_smiles('CC(=O)Oc1ccccc1C(=O)O');
  const salicylic = w.parse_smiles('Oc1ccccc1C(=O)O');
  out.tanimoto_ecfp4 = w.tanimoto_ecfp4(aspirin, salicylic);
  out.smarts_carboxyl = w.smarts_match_atoms('C(=O)[OX2H1]', aspirin);
  const caffeine = w.parse_smiles('Cn1cnc2c1c(=O)n(C)c(=O)n2C');
  out.etkdg_sha256 = await sha256(w.generate_3d_etkdg_coords_json(caffeine));
  [aspirin, salicylic, caffeine].forEach((m) => m.free());
  out.svg_grid_sha256 = await sha256(w.depict_svg_grid('c1ccccc1\nCC(=O)O\nC1CC2CCC1C2', 3));
  const frames = [0, 1].map((k) => ({
    positions: Array.from({ length: 12 }, (_, i) => [i * 1.5 + k, 0.25 * i, -1.0]),
    cell: [[20, 0, 0], [0, 21, 0], [0, 0, 22]],
    time_ps: 2 * k,
    step: 1000 * k,
  }));
  out.trajectory = {};
  for (const fmt of ['xtc', 'trr', 'dcd']) {
    const bytes = w.write_trajectory(JSON.stringify(frames), fmt);
    const back = JSON.parse(w.read_trajectory_json(bytes, fmt, 'cosines'));
    out.trajectory[fmt] = { bytes: bytes.length, sha256: await sha256(Array.from(bytes).join(',')), frames: back.length, last: back[1].positions[11] };
  }
  try {
    w.write_trajectory(JSON.stringify([{ positions: [[0, 0, 0], [0, 8, 0]], cell: [[0, 10, 0], [-20, 0, 0], [0, 0, 30]] }]), 'dcd');
    out.dcd_rotated_cell = 'accepted';
  } catch (error) {
    out.dcd_rotated_cell = String(error).includes('standard orientation') ? 'refused' : String(error);
  }
  const cube = 'fixture\nplane\n0 0 0 0\n2 1 0 0\n2 0 1 0\n2 0 0 1\n0 0 0 0 1 1 1 1\n';
  const mesh = w.cube_isosurface_json(cube, 0.5, 100);
  const { vertices, triangles } = JSON.parse(mesh);
  out.isosurface = {
    sha256: await sha256(mesh),
    metrics: w.surface_mesh_metrics_json(JSON.stringify({ vertices, triangles })),
  };
  return out;
}
