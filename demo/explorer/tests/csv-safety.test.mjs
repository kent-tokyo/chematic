import assert from 'node:assert/strict';
import { CsvLimitError, CsvStreamParser, CsvSyntaxError, CSV_STREAM_LIMITS, parseCsvText } from '../parser.js';
import { csvField, exportToCsv } from '../export.js';

const limits = { maxFieldChars: 4, maxRecordChars: 10, maxColumns: 3,
  maxRecords: 3, maxTotalChars: 30, maxRecordLines: 2 };
function parseInChunks(input, sizes, options = limits) {
  const parser = new CsvStreamParser(options);
  const rows = [];
  let offset = 0;
  for (const size of sizes) {
    rows.push(...parser.push(input.slice(offset, offset + size)));
    offset += size;
  }
  rows.push(...parser.push(input.slice(offset)), ...parser.finish());
  return rows;
}
function expectLimit(input, overrides, resource, line = 1) {
  const p = new CsvStreamParser({ ...limits, ...overrides });
  assert.throws(() => { p.push(input); p.finish(); }, error =>
    error instanceof CsvLimitError && error instanceof CsvSyntaxError && error.resource === resource && error.line === line);
  assert.throws(() => p.push('x'), /closed/);
}

assert(Object.isFrozen(CSV_STREAM_LIMITS));
assert.throws(() => new CsvStreamParser(null), TypeError);
assert.throws(() => new CsvStreamParser({ mystery: 3 }), TypeError);
for (const value of [0, -1, Infinity, NaN, 1.5, '1', Number.MAX_SAFE_INTEGER + 1]) {
  assert.throws(() => new CsvStreamParser({ maxColumns: value }), RangeError);
}
assert.deepEqual(parseInChunks('abcd,x\n', [1, 2, 1]), [['abcd', 'x']]);
expectLimit('abcde', {}, 'field characters');
expectLimit('"a""bcd"', {}, 'field characters');
expectLimit('"a\nbcd"', {}, 'field characters');
assert.deepEqual(parseInChunks('ab,cd,ef\n', [2, 3]), [['ab', 'cd', 'ef']]);
expectLimit('a,b,c,d', {}, 'columns');
expectLimit('a,b,c,', {}, 'columns');
expectLimit('"abc","def"', {}, 'record characters');
assert.deepEqual(parseInChunks('a\nb\nc\n', [2, 2]), [['a'], ['b'], ['c']]);
expectLimit('a\nb\nc\nd\n', {}, 'records', 4);
expectLimit('a'.repeat(31), { maxFieldChars: 40, maxRecordChars: 40 }, 'total characters');
expectLimit('"a\nb\nc"', {}, 'record lines');
assert.deepEqual(parseInChunks('"a\r\nb",c\r\nx,y', [3, 1, 2, 1]), [['a\r\nb', 'c'], ['x', 'y']]);
// Limit failures preserve completed rows from the same chunk and source lines.
{
  const p = new CsvStreamParser({ ...limits, maxFieldChars: 3 });
  try { p.push('x,y\nwide,z\n'); assert.fail('limit not enforced'); }
  catch (e) {
    assert(e instanceof CsvLimitError);
    assert.equal(e.line, 2);
    assert.deepEqual(e.completedRows, [['x', 'y']]);
    assert.equal(e.completedRows[0].sourceLine, 1);
  }
}
{
  const p = new CsvStreamParser();
  assert.throws(() => p.push('"x"bad'), CsvSyntaxError);
  assert.throws(() => p.finish(), /closed/);
}
{
  const p = new CsvStreamParser();
  assert.deepEqual(p.push('a'), []);
  assert.deepEqual(p.finish(), [['a']]);
  assert.throws(() => p.push('b'), /closed/);
  assert.throws(() => p.finish(), /closed/);
}
// Fragmentation cannot alter decoded values, record lines, or the BOM handling.
{
  const input = '\ufeffsmiles,name\r\nC,"a\r\nb"\r\nN,ok';
  const expected = parseCsvText(input);
  for (let split = 0; split <= input.length; split++) {
    const actual = parseInChunks(input, [split], CSV_STREAM_LIMITS);
    assert.deepEqual(actual, expected);
    assert.deepEqual(actual.map(row => row.sourceLine), [1, 2, 4]);
  }
}
// Guard strings even when the column is expected to be numeric, while actual
// finite numeric values remain numeric text rather than apostrophe-prefixed.
for (const value of [' =1+1', '\t=1+1', '\n=1+1', '\u0000@cmd', '\ufeff+123', ' -2']) {
  assert(csvField(value, 'mw').replace(/^"/, '').startsWith("'"));
}
assert.equal(csvField(-1.25, 'logp'), '-1.25');
assert.equal(csvField('safe text', 'name'), 'safe text');
assert.equal(csvField('=1,2', 'name'), '"\'=1,2"');
const exported = exportToCsv([{ index: 0, name: '  =1+1', inputSmiles: 'C', status: 'ok', descriptors: { mw: -1 } }]);
assert(exported.includes("'  =1+1"));
assert(exported.includes(',-1,'));

// Every chunk boundary yields the same resource and starting-line diagnosis.
for (const [input, options, resource, line] of [
  ['a\r\nabcdef', { maxFieldChars: 5 }, 'field characters', 2],
  ['a\n"x\r\ny\r\nz"', { maxRecordLines: 2 }, 'record lines', 2],
  ['a\nb,c,d', { maxColumns: 2 }, 'columns', 2],
  ['a\nbbbbb', { maxRecordChars: 4 }, 'record characters', 2],
]) {
  for (let split = 0; split <= input.length; split++) {
    const p = new CsvStreamParser(options);
    assert.throws(() => { p.push(input.slice(0, split)); p.push(input.slice(split)); p.finish(); },
      error => error instanceof CsvLimitError && error.resource === resource && error.line === line);
  }
}
// The optional initial BOM does not count toward the total decoded-input limit.
assert.deepEqual(parseInChunks('\ufeffa', [1], { ...limits, maxTotalChars: 1 }), [['a']]);
// A line break after a closed quote ends a record, rather than increasing its line span.
assert.deepEqual(parseInChunks('"a"\n"b"', [3], { ...limits, maxRecordLines: 1 }), [['a'], ['b']]);

console.log('CSV safety tests passed');
