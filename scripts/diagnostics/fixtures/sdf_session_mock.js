export default async function init() {}
export function sdf_records_batch_json(sdf, offset, batchSize) {
  return JSON.stringify({input: sdf, offset, batchSize});
}
