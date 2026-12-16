import assert from 'node:assert/strict';
import { SmiStreamParser, SmiStreamError, runSmiStream } from '../smi-stream.js';
import { parseSmiFileText } from '../parser.js';

function tokenize(text, split, options) {
  const parser = new SmiStreamParser(options);
  return [...parser.push(text.slice(0, split)), ...parser.push(text.slice(split)), ...parser.finish()];
}
const input = '\ufeff# header\r\nC methane\rO\u00a0water\n\nN\tamine\n# end\nCl';
const expected = parseSmiFileText(input);
for (let i = 0; i <= input.length; i++) assert.deepEqual(tokenize(input, i), expected);
assert.deepEqual(expected.map((record) => record.sourceLine), [2, 3, 5, 7]);
for (const value of [0, -1, 1.5, NaN, Infinity, Number.MAX_SAFE_INTEGER + 1]) {
  assert.throws(() => new SmiStreamParser({ maxLineChars: value }), RangeError);
  assert.throws(() => new SmiStreamParser({ maxTotalChars: value }), RangeError);
}
{
  const p = new SmiStreamParser({ maxLineChars: 3 });
  try { p.push('C\nCCCC'); assert.fail('missing limit'); }
  catch (e) {
    assert(e instanceof SmiStreamError);
    assert.equal(e.line, 2);
    assert.deepEqual(e.completedRecords, [{ smiles: 'C', name: '', sourceLine: 1 }]);
  }
  assert.throws(() => p.finish(), /closed/);
}
{
  const p = new SmiStreamParser({ maxTotalChars: 2 });
  assert.throws(() => p.push('C\nN'), /input character limit/);
}
{
  const p = new SmiStreamParser();
  assert.throws(() => p.push(null), TypeError);
  assert.deepEqual(p.push('CC'), []);
  assert.deepEqual(p.finish(), [{ smiles: 'CC', name: '', sourceLine: 1 }]);
  assert.throws(() => p.push('x'), /closed/);
}

const encoder = new TextEncoder();
function fakeReader(chunks, failure = null) {
  let i = 0;
  return { cancelled: 0, released: 0,
    async read() {
      if (i < chunks.length) return { value: chunks[i++], done: false };
      if (failure) throw failure;
      return { value: undefined, done: true };
    },
    async cancel() { this.cancelled++; },
    releaseLock() { this.released++; },
  };
}
function parse(rows, start) {
  return rows.map((row, i) => ({ index: start + i, status: row.smiles === 'bad' ? 'error' : 'ok', row, sourceLine: row.sourceLine }));
}
async function run(chunks, options = {}) {
  const reader = options.reader || fakeReader(chunks);
  const batches = [];
  const controller = options.controller || new AbortController();
  const result = await runSmiStream({ reader, signal: controller.signal, owns: () => true, parse,
    onBatch: (rows) => batches.push(rows), yieldControl: async () => {}, chunkSize: 2,
    ...options });
  return { result, batches, reader, controller };
}
{
  const bytes = encoder.encode(input);
  for (let i = 0; i <= bytes.length; i++) {
    const { result, batches, reader } = await run([bytes.slice(0, i), bytes.slice(i)]);
    assert.equal(result.status, 'complete');
    assert.equal(result.processed, 4);
    assert.equal(result.observed, 4);
    assert.equal(result.streamComplete, true);
    assert.deepEqual(batches.flat().map((r) => r.row), expected);
    assert.deepEqual(batches.flat().map((r) => r.index), [0, 1, 2, 3]);
    assert.equal(reader.cancelled, 0);
    assert.equal(reader.released, 1);
  }
}
{
  const { result, batches, reader } = await run([encoder.encode('C\nN\nO\nCl\n')], { maxRecords: 3 });
  assert.equal(result.status, 'client_record_cap');
  assert.equal(result.observed, 4);
  assert.equal(result.processed, 3);
  assert.equal(result.streamComplete, false);
  assert.equal(batches.flat().length, 3);
  assert.equal(reader.cancelled, 1);
}
{
  const { result, batches } = await run([encoder.encode('C\nbad\n')]);
  assert.equal(result.status, 'complete');
  assert.deepEqual(batches.flat().map((r) => r.status), ['ok', 'error']);
}
{
  const { result, batches } = await run([encoder.encode('C\nCCCC')], { limits: { maxLineChars: 3 } });
  assert.equal(result.status, 'smi_limit');
  assert.equal(result.observed, 1);
  assert.equal(result.processed, 1);
  assert.equal(batches[0][0].row.sourceLine, 1);
}
{
  const { result } = await run([encoder.encode('C\n'), new Uint8Array([255])]);
  assert.equal(result.status, 'file_read_failure');
  assert.equal(result.observed, 1);
  assert.equal(result.processed, 1);
  assert.equal(result.streamComplete, false);
}
{
  const { result } = await run([encoder.encode('C\nN\n')], { parse: async () => { throw new Error('worker failed'); } });
  assert.equal(result.status, 'worker_failure');
  assert.equal(result.observed, 2);
  assert.equal(result.processed, 0);
}
{
  const { result } = await run([encoder.encode('C\nN\n')], { parse: async () => [{ index: 1, status: 'ok' }] });
  assert.equal(result.status, 'worker_failure');
  assert.equal(result.processed, 0);
}
{
  const controller = new AbortController(); controller.abort();
  const { result, reader } = await run([], { controller });
  assert.equal(result.status, 'cancelled');
  assert.equal(reader.cancelled, 1);
}
{
  let owns = true;
  let resolve;
  const delayed = new Promise((r) => { resolve = r; });
  const reader = fakeReader([]);
  reader.read = () => delayed;
  const operation = run([], { reader, owns: () => owns });
  owns = false;
  resolve({ done: true });
  const { result } = await operation;
  assert.equal(result.status, 'superseded');
}
{
  const { result } = await run([encoder.encode('C\nN\n# tail\n')], { maxRecords: 2 });
  assert.equal(result.status, 'complete');
  assert.equal(result.observed, 2);
  assert.equal(result.processed, 2);
}
{
  const reader = fakeReader([encoder.encode('C\n')], new Error('read failed'));
  const { result } = await run([], { reader });
  assert.equal(result.status, 'file_read_failure');
  assert.equal(result.processed, 1);
}
{
  const controller = new AbortController();
  let resolveWorker;
  let posted = 0;
  const delayed = new Promise((resolve) => { resolveWorker = resolve; });
  const task = run([encoder.encode('C\nN\n')], { controller,
    parse: () => delayed, onBatch: () => { posted++; } });
  await new Promise((resolve) => setTimeout(resolve, 0));
  controller.abort();
  resolveWorker([{ index: 0, status: 'ok' }, { index: 1, status: 'ok' }]);
  const { result } = await task;
  assert.equal(result.status, 'cancelled');
  assert.equal(result.observed, 2);
  assert.equal(result.processed, 0);
  assert.equal(posted, 0);
}
{
  let owns = true;
  let resolveWorker;
  let posted = 0;
  const delayed = new Promise((resolve) => { resolveWorker = resolve; });
  const task = run([encoder.encode('C\nN\n')], { owns: () => owns,
    parse: () => delayed, onBatch: () => { posted++; } });
  await new Promise((resolve) => setTimeout(resolve, 0));
  owns = false;
  resolveWorker([{ index: 0, status: 'ok' }, { index: 1, status: 'ok' }]);
  const { result } = await task;
  assert.equal(result.status, 'superseded');
  assert.equal(result.processed, 0);
  assert.equal(posted, 0);
}
console.log('SMI streaming tests passed');
