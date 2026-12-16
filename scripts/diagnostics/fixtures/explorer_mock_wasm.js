export default async function init() {}
export function parse_smiles(s) {
  if (s === 'INVALID' || s === 'C1CC') throw new Error('invalid SMILES');
  if (s === 'SLOW') { const end = performance.now() + 1000; while (performance.now() < end) {} }
  return {canonical_smiles: () => s, canonicalSmiles: () => s,
    searchDescriptorsJson: () => get_descriptors_json(), formula: () => 'C', free: () => {},
    depict_svg: () => '<svg xmlns="http://www.w3.org/2000/svg"></svg>',
    depict_svg_opts: () => '<svg xmlns="http://www.w3.org/2000/svg"></svg>'};
}
export function get_descriptors_json() { return JSON.stringify({mw:12,logP:0,tpsa:0,hbd:0,hba:0,rotatableBonds:0,qed:0.5,lipinskiPasses:true,painsPasses:true}); }
export function pains_matches_json() { return '[]'; }
export function tanimoto_smiles() { return 1; }
export class DepictOptions { set_width() {} set_height() {} free() {} }
export function sdf_records_batch_json() { return JSON.stringify({schema_version:1,operation:'sdf_records_batch',status:'complete',offset:0,next_offset:0,record_count:0,records:[]}); }

export const parseSmiles = parse_smiles;
