// Plain node:assert unit tests for the Local Compound Explorer's pure
// functions -- same lightweight convention as
// crates/chematic-wasm/tests/*.test.mjs (no test framework).
//
// Run: node demo/explorer/tests/explorer.test.mjs

import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));

const { createCsvDecoder, CsvSyntaxError, CsvStreamParser, parseCsvText, detectColumns, csvRowsToRawRecords, csvRowsFromColumnChoice, csvRowToRawRecord, parseSmiFileText, sdfEntryToRawRecord } =
  await import(path.join(__dirname, "..", "parser.js"));
const { validateWorkerAnalysis } = await import(path.join(__dirname, "..", "worker-validation.js"));
const { awaitOwned, SUPERSEDED, trackReaderCancellation } = await import(path.join(__dirname, "..", "import-ownership.js"));
const { runImportChunks, validateImportResponse } = await import(path.join(__dirname, "..", "import-chunks.js"));
const { createWorkerBroker } = await import(path.join(__dirname, "..", "worker-broker.js"));
const { createSdfSession } = await import(path.join(__dirname, "..", "sdf-session.js"));
const { validateSdfBatch, runSdfBatches, countSdfStereoWarnings } = await import(path.join(__dirname, "..", "sdf-batch.js"));
const { applyFilters, buildComparator, matchesFreeText } =
  await import(path.join(__dirname, "..", "table.js"));
const { scoreSimilarity, formatSimilarityOutcome } = await import(path.join(__dirname, "..", "similarity.js"));
const { csvField, exportToCsv, CSV_COLUMNS } =
  await import(path.join(__dirname, "..", "export.js"));
const {
  countProcessedRecords,
  formatBatchOutcome,
  formatStreamingBatchOutcome,
  summarizeKnownLengthBatch,
  summarizeStreamingBatch,
} =
  await import(path.join(__dirname, "..", "batch-accounting.js"));

// ---------------------------------------------------------------------------
// batch-accounting.js: explicit incomplete input accounting
// ---------------------------------------------------------------------------

console.log("=== batch accounting ===");
assert.deepEqual(countProcessedRecords([{status: 'ok'}, {status: 'error'}, {status: 'error'}]),
  {accepted: 1, rejected: 2});
assert.throws(() => countProcessedRecords([{status: 'pending'}]), /terminal status/);
{
  const outcome = summarizeKnownLengthBatch({ inputCount: 3, completedCount: 3 });
  assert.deepEqual(outcome, {
    inputCount: 3, completedCount: 3, unprocessedCount: 0,
    complete: true, terminalReason: null,
  });
  assert.equal(formatBatchOutcome(outcome, { acceptedCount: 2, rejectedCount: 1 }),
    "2 loaded, 1 failed to parse.");
}
{
  const outcome = summarizeKnownLengthBatch({
    inputCount: 100_001, completedCount: 100_000, terminalReason: "client_record_cap",
  });
  assert.equal(outcome.unprocessedCount, 1);
  assert.equal(outcome.complete, false);
  assert.equal(formatBatchOutcome(outcome, { acceptedCount: 100_000, rejectedCount: 0 }),
    "100000 loaded, 0 failed to parse; 1 not processed (client_record_cap; complete=false).");
}
assert.throws(
  () => summarizeKnownLengthBatch({ inputCount: 3, completedCount: 2 }),
  /terminal reason/,
);
{
  const outcome = summarizeStreamingBatch({
    observedInputCount: 3, completedCount: 3, streamComplete: true,
  });
  assert.deepEqual(outcome, {
    inputKind: "unknown_length_stream",
    observedInputCount: 3,
    completedCount: 3,
    unprocessedObservedCount: 0,
    unreadInput: 0,
    complete: true,
    terminalReason: null,
  });
  assert.equal(formatStreamingBatchOutcome(outcome, { acceptedCount: 2, rejectedCount: 1 }),
    "2 loaded, 1 failed to parse.");
}
{
  const outcome = summarizeStreamingBatch({
    observedInputCount: 1, completedCount: 1, streamComplete: true,
  });
  assert.equal(formatStreamingBatchOutcome(outcome, { acceptedCount: 1, rejectedCount: 0 }),
    "1 molecule loaded.");
}
{
  // One Worker chunk was posted before cancellation. Its rows are observed but
  // unprocessed; later CSV input is unknown and is never counted as skipped.
  const outcome = summarizeStreamingBatch({
    observedInputCount: 100, completedCount: 0, streamComplete: false, terminalReason: "cancelled",
  });
  assert.equal(outcome.unprocessedObservedCount, 100);
  assert.equal(outcome.unreadInput, "unknown");
  assert.equal(formatStreamingBatchOutcome(outcome, { acceptedCount: 0, rejectedCount: 0 }),
    "0 loaded, 0 failed to parse; 100 observed rows not processed; unread input=unknown (cancelled; complete=false).");
}
assert.throws(
  () => summarizeStreamingBatch({ observedInputCount: 1, completedCount: 1, streamComplete: false }),
  /terminal reason/,
);
console.log("batch accounting: all assertions passed");

// ---------------------------------------------------------------------------
// parser.js: parseCsvText
// ---------------------------------------------------------------------------

console.log("=== parseCsvText ===");
{
  const rows = parseCsvText("name,smiles\naspirin,CC(=O)O\n");
  assert.deepEqual(rows, [["name", "smiles"], ["aspirin", "CC(=O)O"]]);
}
{
  // quoted field containing a comma
  const rows = parseCsvText('name,smiles\n"a, b",CCO\n');
  assert.deepEqual(rows, [["name", "smiles"], ["a, b", "CCO"]]);
}
{
  // quoted field containing an embedded real newline
  const rows = parseCsvText('name,notes\n"line1\nline2",x\n');
  assert.deepEqual(rows, [["name", "notes"], ["line1\nline2", "x"]]);
}
{
  // doubled-quote escaping
  const rows = parseCsvText('name,notes\n"He said ""hi""",x\n');
  assert.deepEqual(rows, [["name", "notes"], ['He said "hi"', "x"]]);
}
{
  // no trailing newline
  const rows = parseCsvText("a,b\n1,2");
  assert.deepEqual(rows, [["a", "b"], ["1", "2"]]);
}
{
  // CRLF line endings
  const rows = parseCsvText("a,b\r\n1,2\r\n");
  assert.deepEqual(rows, [["a", "b"], ["1", "2"]]);
}
{
  // bare CR line endings
  const rows = parseCsvText("a,b\r1,2\r");
  assert.deepEqual(rows, [["a", "b"], ["1", "2"]]);
}
{
  // BOM stripped
  const rows = parseCsvText("﻿a,b\n1,2\n");
  assert.deepEqual(rows, [["a", "b"], ["1", "2"]]);
}
{
  // Every structurally meaningful boundary may split across stream chunks.
  const parser = new CsvStreamParser();
  const rows = [
    ...parser.push("﻿name,notes\r"),
    ...parser.push('\n"a,'),
    ...parser.push(' b","line1\nli'),
    ...parser.push('ne2 with ""quote"""\r'),
    ...parser.push("\nsecond,plain"),
    ...parser.finish(),
  ];
  assert.deepEqual(rows, [
    ["name", "notes"],
    ["a, b", 'line1\nline2 with "quote"'],
    ["second", "plain"],
  ]);
}
{
  const parser = new CsvStreamParser();
  const rows = [...parser.push(''), ...parser.push('\ufeffsmiles,name\r'),
    ...parser.push('\nCC,"a\r'), ...parser.push('\nb"\n,missing\n'), ...parser.finish()];
  assert.deepEqual(rows.map((row) => row.sourceLine), [1, 2, 4]);
  assert.deepEqual(csvRowsToRawRecords(rows, 0, 1), [
    { name: 'a\r\nb', smiles: 'CC', sourceLine: 2 },
    { name: 'missing', smiles: '', sourceLine: 4, sourceError: 'Missing SMILES in CSV row.' },
  ]);
}
{
  const parser = new CsvStreamParser();
  const rows = [...parser.push('smiles,name\nCC,good\n"bad'), ...parser.push('\ncontinued')];
  assert.equal(rows.length, 2);
  assert.throws(() => parser.finish(), (error) => error instanceof CsvSyntaxError && error.line === 3);
  assert.throws(() => parseCsvText('smiles,name\n"CC,broken'), /Unterminated quoted field/);
  assert.deepEqual(parseCsvText('smiles\n"CC"'), [['smiles'], ['CC']]);
}
{
  assert.throws(() => parseCsvText('smiles\n"CC"O\n'), /Unexpected character after closing quote/);
  const parser = new CsvStreamParser();
  parser.push('smiles,name\n"CC"');
  assert.throws(() => parser.push('O,name\n'), (error) => error instanceof CsvSyntaxError && error.line === 2);
  assert.deepEqual(parseCsvText('smiles,name\n"CC","a""b"\r\n'), [['smiles', 'name'], ['CC', 'a"b']]);
}
console.log("parseCsvText: all assertions passed");

// ---------------------------------------------------------------------------
// parser.js: detectColumns
// ---------------------------------------------------------------------------

console.log("=== detectColumns ===");
{
  assert.deepEqual(detectColumns(["name", "smiles"]), { smilesCol: 1, nameCol: 0 });
  assert.deepEqual(detectColumns(["ID", "SMILES"]), { smilesCol: 1, nameCol: 0 });
  assert.deepEqual(detectColumns(["compound", "canonical_smiles"]), { smilesCol: 1, nameCol: 0 });
  assert.deepEqual(detectColumns(["Structure", "Name"]), { smilesCol: 0, nameCol: 1 });
  assert.deepEqual(detectColumns(["foo", "bar"]), { smilesCol: null, nameCol: null });
  assert.deepEqual(detectColumns(["smiles", "SMILES", "name"]), { smilesCol: null, nameCol: 2 });
  assert.deepEqual(detectColumns(["smiles", "canonical_smiles", "id"]), { smilesCol: null, nameCol: 2 });
  // case-insensitive
  assert.deepEqual(detectColumns(["SmIlEs"]), { smilesCol: 0, nameCol: null });
}
console.log("detectColumns: all assertions passed");

// ---------------------------------------------------------------------------
// parser.js: csvRowsToRawRecords
// ---------------------------------------------------------------------------

console.log("=== csvRowsToRawRecords ===");
{
  const rows = [["name", "smiles"], ["aspirin", "CC(=O)O"], ["", ""], ["", "CCO"]];
  const records = csvRowsToRawRecords(rows, 1, 0);
  assert.deepEqual(records, [
    { name: "aspirin", smiles: "CC(=O)O" },
    { name: "", smiles: "CCO" },
  ]);
}
{
  // no name column
  const rows = [["smiles"], ["CCO"]];
  const records = csvRowsToRawRecords(rows, 0, null);
  assert.deepEqual(records, [{ name: "", smiles: "CCO" }]);
}
{
  const rows = [["name", "smiles"], ["missing", ""], ["", ""], ["ethanol", "CCO"]];
  assert.deepEqual(csvRowsToRawRecords(rows, 1, 0), [
    { name: "missing", smiles: "", sourceError: "Missing SMILES in CSV row." },
    { name: "ethanol", smiles: "CCO" },
  ]);
  assert.deepEqual(rows.slice(1).map((row) => csvRowToRawRecord(row, 1, 0)).filter(Boolean), csvRowsToRawRecords(rows, 1, 0));
}
console.log("csvRowsToRawRecords: all assertions passed");

// ---------------------------------------------------------------------------
// parser.js: parseSmiFileText
// ---------------------------------------------------------------------------

console.log("=== parseSmiFileText ===");
{
  const records = parseSmiFileText("CCO\tethanol\nc1ccccc1  benzene\n\nCC(=O)O\n");
  assert.deepEqual(records, [
    { smiles: "CCO", name: "ethanol", sourceLine: 1 },
    { smiles: "c1ccccc1", name: "benzene", sourceLine: 2 },
    { smiles: "CC(=O)O", name: "", sourceLine: 4 },
  ]);
}
{
  const records = parseSmiFileText("# comments\r\n  # indented\r\nCCO ethanol\r\nC#N nitrile\r\n");
  assert.deepEqual(records, [
    { smiles: "CCO", name: "ethanol", sourceLine: 3 },
    { smiles: "C#N", name: "nitrile", sourceLine: 4 },
  ]);
}
console.log("parseSmiFileText: all assertions passed");

// ---------------------------------------------------------------------------
// table.js: matchesFreeText / applyFilters / buildComparator
// ---------------------------------------------------------------------------

console.log("=== matchesFreeText ===");
{
  const rec = { name: "Aspirin", inputSmiles: "CC(=O)O", canonicalSmiles: "CC(=O)O", formula: "C9H8O4" };
  assert.equal(matchesFreeText(rec, "aspirin"), true);
  assert.equal(matchesFreeText(rec, "ASPIRIN"), true);
  assert.equal(matchesFreeText(rec, "c9h8o4"), true);
  assert.equal(matchesFreeText(rec, "ibuprofen"), false);
  assert.equal(matchesFreeText(rec, ""), true);
  assert.equal(matchesFreeText(rec, "   "), true);
  assert.equal(matchesFreeText({ errorMessage: "Invalid ring closure" }, "RING closure"), true);
  assert.equal(matchesFreeText({ errorMessage: null }, "ring"), false);
}
console.log("matchesFreeText: all assertions passed");

function makeRecord(overrides) {
  return {
    index: 0, name: "mol", inputSmiles: "C", canonicalSmiles: "C", formula: "CH4",
    status: "ok",
    descriptors: {
      mw: 100, logP: 1, tpsa: 20, hbd: 1, hba: 1, rotatableBonds: 0, qed: 0.5,
      lipinskiPasses: true, painsPasses: true, veberPasses: true, eganPasses: true,
      ghosePasses: true, reosPasses: true,
    },
    painsAlerts: [], similarity: null, errorMessage: null,
    ...overrides,
  };
}

console.log("=== applyFilters ===");
{
  const records = [
    makeRecord({ index: 0, name: "A", descriptors: { ...makeRecord().descriptors, mw: 100, logP: 1, lipinskiPasses: true, painsPasses: true } }),
    makeRecord({ index: 1, name: "B", descriptors: { ...makeRecord().descriptors, mw: 500, logP: 6, lipinskiPasses: false, painsPasses: false } }),
    makeRecord({ index: 2, name: "C", status: "error", descriptors: null, errorMessage: "bad smiles" }),
  ];

  // no filters -> everything passes
  assert.equal(applyFilters(records, {}).length, 3);

  // validOnly excludes the error row
  assert.deepEqual(applyFilters(records, { validOnly: true }).map((r) => r.index), [0, 1]);

  // lipinskiPass
  assert.deepEqual(applyFilters(records, { lipinskiPass: true }).map((r) => r.index), [0]);

  // painsPass
  assert.deepEqual(applyFilters(records, { painsPass: true }).map((r) => r.index), [0]);

  // mw range
  assert.deepEqual(applyFilters(records, { mwMin: 200 }).map((r) => r.index), [1]);
  assert.deepEqual(applyFilters(records, { mwMax: 200 }).map((r) => r.index), [0]);

  // combined filters
  assert.deepEqual(
    applyFilters(records, { validOnly: true, mwMax: 200, lipinskiPass: true }).map((r) => r.index),
    [0]
  );

  // free text
  assert.deepEqual(applyFilters(records, { text: "B" }).map((r) => r.index), [1, 2]);

  // similarityMin excludes records with null similarity
  const withSim = [
    makeRecord({ index: 0, similarity: 0.9 }),
    makeRecord({ index: 1, similarity: 0.1 }),
    makeRecord({ index: 2, similarity: null }),
  ];
  assert.deepEqual(applyFilters(withSim, { similarityMin: 0.5 }).map((r) => r.index), [0]);
}
console.log("applyFilters: all assertions passed");

console.log("=== buildComparator ===");
{
  const records = [
    makeRecord({ index: 0, name: "Charlie", descriptors: { ...makeRecord().descriptors, mw: 300 } }),
    makeRecord({ index: 1, name: "Alice", descriptors: { ...makeRecord().descriptors, mw: 100 } }),
    makeRecord({ index: 2, name: "Bob", descriptors: { ...makeRecord().descriptors, mw: 200 } }),
  ];

  const byNameAsc = [...records].sort(buildComparator("name", "asc"));
  assert.deepEqual(byNameAsc.map((r) => r.name), ["Alice", "Bob", "Charlie"]);

  const byNameDesc = [...records].sort(buildComparator("name", "desc"));
  assert.deepEqual(byNameDesc.map((r) => r.name), ["Charlie", "Bob", "Alice"]);

  const byMwAsc = [...records].sort(buildComparator("mw", "asc"));
  assert.deepEqual(byMwAsc.map((r) => r.mw ?? r.descriptors.mw), [100, 200, 300]);

  // similarity: nulls always sort last, regardless of direction
  const withSim = [
    makeRecord({ index: 0, name: "A", similarity: null }),
    makeRecord({ index: 1, name: "B", similarity: 0.2 }),
    makeRecord({ index: 2, name: "C", similarity: 0.8 }),
  ];
  assert.deepEqual(
    [...withSim].sort(buildComparator("similarity", "desc")).map((r) => r.name),
    ["C", "B", "A"]
  );
  assert.deepEqual(
    [...withSim].sort(buildComparator("similarity", "asc")).map((r) => r.name),
    ["B", "C", "A"]
  );

  // inputOrder
  const byInputOrder = [...records].sort(buildComparator("inputOrder", "asc"));
  assert.deepEqual(byInputOrder.map((r) => r.index), [0, 1, 2]);
}
console.log("buildComparator: all assertions passed");

// ---------------------------------------------------------------------------
// export.js: csvField / exportToCsv
// ---------------------------------------------------------------------------

console.log("=== csvField ===");
{
  // a legitimate negative number must NOT be guarded (not in GUARDED_COLUMNS)
  assert.equal(csvField(-1.03, "logp"), "-1.03");
  assert.equal(csvField(-8.6477, "mw"), "-8.6477");

  // a guarded string column starting with '=' gets the OWASP apostrophe guard
  assert.equal(csvField("=SUM(A1)", "name"), "'=SUM(A1)");
  assert.equal(csvField("+1234", "input_smiles"), "'+1234");
  assert.equal(csvField("-1234", "formula"), "'-1234");
  assert.equal(csvField("@cmd", "error"), "'@cmd");
  assert.equal(csvField("\tx", "parse_status"), "'\tx");

  // ordinary strings are untouched
  assert.equal(csvField("aspirin", "name"), "aspirin");

  // RFC4180 quoting applies independently of the guard
  assert.equal(csvField("a,b", "name"), '"a,b"');
  assert.equal(csvField('say "hi"', "name"), '"say ""hi"""');
  assert.equal(csvField("=SUM(A1),B1", "name"), '"\'=SUM(A1),B1"');

  // null/undefined become empty string
  assert.equal(csvField(null, "similarity"), "");
  assert.equal(csvField(undefined, "similarity"), "");

  // booleans render as their string form, no guard
  assert.equal(csvField(true, "lipinski_passes"), "true");
  assert.equal(csvField(false, "pains_passes"), "false");
}
console.log("csvField: all assertions passed");

console.log("=== exportToCsv ===");
{
  const records = [
    makeRecord({
      index: 0, sourceLine: 12, name: "Caffeine", inputSmiles: "Cn1cnc2c1c(=O)n(C)c(=O)n2C", canonicalSmiles: "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
      formula: "C8H10N4O2",
      descriptors: { mw: 194.19, logP: -1.03, tpsa: 61.8, hbd: 0, hba: 3, rotatableBonds: 0, qed: 0.6,
        lipinskiPasses: true, painsPasses: true, veberPasses: true, eganPasses: true, ghosePasses: true, reosPasses: true },
      similarity: 0.42,
    }),
    makeRecord({ index: 1, name: "Bad", status: "error", descriptors: null, errorMessage: "unexpected char" }),
  ];

  const csv = exportToCsv(records);
  const lines = csv.trim().split("\r\n");
  assert.equal(lines.length, 3); // header + 2 records
  assert.equal(lines[0], CSV_COLUMNS.join(","));

  const row0 = lines[1].split(",");
  assert.equal(row0[0], "0"); // input_index
  assert.equal(row0[1], "Caffeine"); // name
  assert.equal(row0[5], "194.19"); // mw
  assert.equal(row0[6], "-1.03"); // logp -- unguarded negative number
  assert.equal(row0[14], "0.42"); // similarity
  assert.equal(row0[16], "");
  assert.equal(row0[17], "12"); // physical CSV source line

  const row1 = lines[2].split(",");
  assert.equal(row1[1], "Bad");
  assert.equal(row1[14], ""); // similarity empty when null
  assert.equal(row1[15], "error"); // parse_status
  assert.equal(row1[16], "unexpected char"); // error
}
console.log("exportToCsv: all assertions passed");

console.log("\nexplorer.test.mjs: all assertions passed");

{
  let owned = true;
  let complete;
  const delayed = new Promise((resolve) => { complete = resolve; });
  const waiting = awaitOwned(delayed, () => owned);
  owned = false;
  complete('stale data');
  assert.equal(await waiting, SUPERSEDED);
  assert.equal(await awaitOwned(Promise.reject(new Error('stale error')), () => false), SUPERSEDED);
  await assert.rejects(awaitOwned(Promise.reject(new Error('current error')), () => true), /current error/);
  assert.equal(await awaitOwned(Promise.resolve('current'), () => true), 'current');
}

{
  let batches = [];
  const signal = new AbortController().signal;
  const common = { rows: [{}, {}, {}], chunkSize: 2, signal, owns: () => true,
    onBatch: (records) => batches.push(records), yieldControl: async () => {} };
  const run = await runImportChunks({...common, parse: async (chunk, start) => {
    if (start === 2) throw new Error('Worker unavailable');
    return chunk.map((_, i) => ({index: start + i, status: 'ok'}));
  }});
  assert.equal(run.status, 'worker_failure');
  assert.equal(run.processed, 2);
  assert.match(run.error, /Worker unavailable/);
  assert.equal(batches.length, 1);
  const invalid = await runImportChunks({...common, parse: async () => [{index: 5, status: 'ok'}]});
  assert.equal(invalid.status, 'worker_failure');
  assert.equal(invalid.processed, 0);
  let owned = true, finish;
  const pending = runImportChunks({...common, owns: () => owned,
    parse: () => new Promise((resolve) => { finish = resolve; })});
  owned = false;
  finish([{index: 0, status: 'ok'}, {index: 1, status: 'ok'}]);
  assert.equal((await pending).status, 'superseded');
  assert.equal(batches.length, 1);
}

{
  const chunk = [{}, {}];
  assert.doesNotThrow(() => validateImportResponse(chunk, 10, [{index: 10, status: 'ok'}, {index: 11, status: 'error'}]));
  assert.throws(() => validateImportResponse(chunk, 10, [{index: 10, status: 'ok'}]), /invalid/);
  assert.throws(() => validateImportResponse(chunk, 10, [{index: 11, status: 'ok'}, {index: 10, status: 'ok'}]), /invalid/);
  for (const reason of ['worker_failure', 'csv_syntax', 'file_read_failure']) {
    const outcome = summarizeStreamingBatch({observedInputCount: 5, completedCount: 2, streamComplete: false, terminalReason: reason});
    assert.equal(outcome.unprocessedObservedCount, 3);
    assert.equal(outcome.unreadInput, 'unknown');
  }
}

{
  const rows = [{index: 10, smiles: 'CC'}, {index: 30, smiles: 'C'}];
  let committed = [];
  const result = await runImportChunks({rows, chunkSize: 2, signal: new AbortController().signal,
    owns: () => true, parse: async () => [{index: 10, status: 'ok'}, {index: 30, status: 'error'}],
    onBatch: (batch) => { committed = batch; }, yieldControl: async () => {}});
  assert.equal(result.status, 'complete');
  assert.deepEqual(committed.map((record) => record.index), [10, 30]);
  const invalid = await runImportChunks({rows, chunkSize: 2, signal: new AbortController().signal,
    owns: () => true, parse: async () => [{index: 30, status: 'ok'}, {index: 10, status: 'error'}],
    onBatch: () => { throw new Error('must not accept reordered responses'); }, yieldControl: async () => {}});
  assert.equal(invalid.status, 'worker_failure');
}

{
  const posted = [];
  let terminated = 0;
  const worker = {postMessage: (message) => posted.push(message), terminate: () => { terminated++; }};
  const broker = createWorkerBroker(worker);
  const first = broker.request('parse');
  const second = broker.request('parse');
  broker.receive({requestId: posted[1].requestId, type: 'parsed', records: [2]});
  broker.receive({requestId: posted[0].requestId, type: 'parsed', records: [1]});
  assert.deepEqual((await first).records, [1]);
  assert.deepEqual((await second).records, [2]);
  const pending = broker.request('parse');
  broker.close(new Error('worker stopped'));
  await assert.rejects(pending, /worker stopped/);
  await assert.rejects(broker.request('parse'), /worker stopped/);
  broker.close();
  assert.equal(terminated, 1);
  const throwing = createWorkerBroker({postMessage: () => { throw new Error('clone failed'); }, terminate: () => {}});
  await assert.rejects(throwing.request('parse'), /clone failed/);
  throwing.close();
}

{
  let calls = 0;
  const controller = new AbortController();
  const tracking = trackReaderCancellation({cancel: () => { calls++; return Promise.reject(new Error('already closed')); }}, controller.signal);
  controller.abort();
  tracking.cancel();
  assert.equal(calls, 1);
  tracking.dispose();
  const alreadyAborted = new AbortController(); alreadyAborted.abort();
  const second = trackReaderCancellation({cancel: () => { calls++; }}, alreadyAborted.signal);
  assert.equal(calls, 2);
  second.dispose();
}
{
  let calls = 0;
  const controller = new AbortController();
  const tracking = trackReaderCancellation({cancel: () => { calls++; }}, controller.signal);
  tracking.dispose();
  controller.abort();
  assert.equal(calls, 0);
}

// Choosing an unconventional SMILES header must retain recognized names.
{
  const rows = parseCsvText('molecule,name\nCCO,ethanol\n');
  assert.deepEqual(csvRowsFromColumnChoice(rows, 0), [{name: 'ethanol', smiles: 'CCO', sourceLine: 2}]);
  assert.deepEqual(csvRowsFromColumnChoice(rows, 1), [{name: '', smiles: 'ethanol', sourceLine: 2}]);
}

{
  const record = { canonicalSmiles: 'CCO', similarity: 0.9 };
  assert.equal(scoreSimilarity(record, 'C', () => { throw new Error('bad fingerprint'); }), false);
  assert.equal(record.similarity, null);
  assert.match(record.similarityError, /bad fingerprint/);
  const csv = exportToCsv([makeRecord({similarityError: '=bad formula'})]);
  assert.match(csv, /'=bad formula/);
  assert.equal(scoreSimilarity(record, 'C', () => 0.25), true);
  assert.equal(record.similarity, 0.25);
  assert.equal(record.similarityError, null);
}

assert.equal(formatSimilarityOutcome(4, 10, 1, true), 'Similarity search cancelled: 4/10 processed, 1 failed; 6 not processed.');
assert.equal(formatSimilarityOutcome(3, 3, 1, false), 'Similarity search complete: 2 scored, 1 failed (ECFP4, radius 2, 2048 bits).');
assert.throws(() => formatSimilarityOutcome(4, 3, 0, true), /invalid/);
assert.throws(() => formatSimilarityOutcome(1, 3, 0, false), /invalid/);
// CSV streaming must flush the decoder at EOF and reject malformed input.
{
  const decode = createCsvDecoder();
  assert.equal(decode(Uint8Array.from([0x43, 0xe3, 0x81])), "C");
  assert.equal(decode(Uint8Array.from([0x82])), "あ");
  assert.equal(decode(undefined, true), "");
  const truncated = createCsvDecoder();
  truncated(Uint8Array.from([0xe3, 0x81]));
  assert.throws(() => truncated(undefined, true), TypeError);
  assert.throws(() => createCsvDecoder()(Uint8Array.from([0xff])), TypeError);
}

// Bare quotes cannot delimit a CSV field after unquoted content has begun.
{
  assert.throws(() => parseCsvText('smiles,name\nCCO,bad"name\n'),
    (error) => error instanceof CsvSyntaxError && error.line === 2);
  const parser = new CsvStreamParser();
  parser.push('smiles,name\r\nCCO,ba');
  assert.throws(() => parser.push('d"name'),
    (error) => error instanceof CsvSyntaxError && error.line === 2);
  assert.deepEqual(parseCsvText('smiles,name\nCCO,"a""b"\n')[1], ['CCO', 'a"b']);
}

{
  const parser = new CsvStreamParser();
  try {
    parser.push('smiles,name\nCCO,good\nC,bad"quote\n');
    assert.fail('expected a syntax error');
  } catch (error) {
    assert.ok(error instanceof CsvSyntaxError);
    assert.deepEqual(error.completedRows.map((row) => [...row]), [['smiles', 'name'], ['CCO', 'good']]);
    assert.deepEqual(error.completedRows.map((row) => row.sourceLine), [1, 2]);
  }
}

// Invalid Worker analysis becomes a row-level error rather than breaking rendering.
{
  const valid = {mw: 12, logP: 0, tpsa: 0, hbd: 0, hba: 0, rotatableBonds: 0, qed: 0.5, lipinskiPasses: true, painsPasses: true};
  assert.doesNotThrow(() => validateWorkerAnalysis(valid, ['alert']));
  for (const value of [null, '12', NaN, Infinity]) {
    assert.throws(() => validateWorkerAnalysis({...valid, mw: value}, []), /mw/);
  }
  assert.throws(() => validateWorkerAnalysis({...valid, painsPasses: 'true'}, []), /painsPasses/);
  assert.throws(() => validateWorkerAnalysis(valid, [null]), /PAINS/);
}

// SDF errors remain tied to their source record and visible to the worker.
assert.deepEqual(sdfEntryToRawRecord({ input_index: 3, status: 'rejected', error: 'Invalid count line' }),
  { index: 3, name: 'SDF record 4', smiles: '', sourceError: 'Invalid count line' });
assert.match(sdfEntryToRawRecord({ input_index: 1, status: 'rejected' }).sourceError, /rejected/);

{
  const manifest = { schema_version: 1, operation: 'sdf_records_batch', status: 'partial', offset: 4, next_offset: 6, record_count: 2,
    records: [{input_index: 4, status: 'accepted', record: {name: 'a', smiles: 'C'}}, {input_index: 5, status: 'rejected', record: null}] };
  assert.doesNotThrow(() => validateSdfBatch(manifest, 4, 64));
  assert.throws(() => validateSdfBatch({...manifest, records: [{...manifest.records[0], record: {...manifest.records[0].record, stereo_diagnostics: [{atom_idx: -1, reason: 'bad'}]}}, manifest.records[1]]}, 4, 64), /invalid/);
  assert.throws(() => validateSdfBatch({...manifest, records: [{...manifest.records[0], record: {...manifest.records[0].record, properties: {ID: 2}}}, manifest.records[1]]}, 4, 64), /invalid/);
  assert.throws(() => validateSdfBatch({...manifest, next_offset: 7}, 4, 64), /invalid/);
  assert.throws(() => validateSdfBatch({...manifest, record_count: 1}, 4, 64), /invalid/);
  assert.throws(() => validateSdfBatch({...manifest, records: [...manifest.records].reverse()}, 4, 64), /out-of-order/);
  assert.throws(() => validateSdfBatch({...manifest, records: [{...manifest.records[0], status: 'unknown'}, manifest.records[1]]}, 4, 64), /invalid/);
  assert.throws(() => validateSdfBatch({...manifest, status: 'partial', records: [], record_count: 0, next_offset: 4}, 4, 64), /invalid/);
  assert.doesNotThrow(() => validateSdfBatch({...manifest, status: 'complete', records: [], record_count: 0, next_offset: 4}, 4, 64));
}

{
  let owns = true;
  let finishRead;
  const delayed = new Promise((resolve) => { finishRead = resolve; });
  let acceptedBatches = 0;
  const signal = new AbortController().signal;
  const manifest = { schema_version: 1, operation: 'sdf_records_batch', status: 'complete', offset: 0, next_offset: 1, record_count: 1,
    records: [{input_index: 0, status: 'accepted', record: {name: 'a', smiles: 'C'}}] };
  const operation = runSdfBatches({text: '', signal, owns: () => owns, batchSize: 64,
    readBatch: () => delayed, analyzeBatch: async () => [{index: 0, status: 'ok'}],
    onBatch: () => { acceptedBatches++; }, yieldControl: async () => {}});
  owns = false;
  finishRead(manifest);
  assert.equal((await operation).status, 'superseded');
  assert.equal(acceptedBatches, 0);
  let finishAnalysis;
  owns = true;
  const analyzing = runSdfBatches({text: '', signal, owns: () => owns, batchSize: 64,
    readBatch: async () => manifest, analyzeBatch: () => new Promise((resolve) => { finishAnalysis = resolve; }),
    onBatch: () => { acceptedBatches++; }, yieldControl: async () => {}});
  await Promise.resolve();
  owns = false;
  finishAnalysis([{index: 0, status: 'ok'}]);
  assert.equal((await analyzing).status, 'superseded');
  assert.equal(acceptedBatches, 0);
}
{
  const controller = new AbortController();
  const batch = {schema_version: 1, operation: 'sdf_records_batch', status: 'complete', offset: 0, next_offset: 1, record_count: 1,
    records: [{input_index: 0, status: 'rejected', record: null}]};
  let committed = 0;
  const options = {text: '', signal: controller.signal, owns: () => true, batchSize: 64,
    readBatch: async () => batch, analyzeBatch: async () => [{index: 0, status: 'error'}],
    onBatch: () => { committed++; }, yieldControl: async () => {}};
  const completed = await runSdfBatches(options);
  assert.deepEqual(completed, {status: 'complete', offset: 1, accepted: 0, rejected: 1});
  assert.equal(committed, 1);
  options.analyzeBatch = async () => { controller.abort(); return [{index: 0, status: 'error'}]; };
  const cancelled = await runSdfBatches(options);
  assert.deepEqual(cancelled, {status: 'cancelled', offset: 0, accepted: 0, rejected: 0, observed: 1});
  assert.equal(committed, 1);
}

{
  const first = {schema_version: 1, operation: 'sdf_records_batch', status: 'partial', offset: 0, next_offset: 1, record_count: 1,
    records: [{input_index: 0, status: 'accepted', record: {name: 'a', smiles: 'C'}}]};
  const second = {schema_version: 1, operation: 'sdf_records_batch', status: 'complete', offset: 1, next_offset: 2, record_count: 1,
    records: [{input_index: 1, status: 'accepted', record: {name: 'b', smiles: 'N'}}]};
  const committed = [];
  const outcome = await runSdfBatches({text: '', signal: new AbortController().signal, owns: () => true, batchSize: 1,
    readBatch: async (_, offset) => offset === 0 ? first : second,
    analyzeBatch: async (_, offset) => { if (offset) throw new Error('worker failed'); return [{index: 0, status: 'ok'}]; },
    onBatch: (records) => committed.push(...records), yieldControl: async () => {}});
  assert.equal(outcome.status, 'worker_failure');
  assert.equal(outcome.observed, 2);
  assert.equal(outcome.offset, 1);
  assert.equal(committed.length, 1);
  const accounting = summarizeStreamingBatch({observedInputCount: outcome.observed, completedCount: committed.length,
    streamComplete: false, terminalReason: outcome.status});
  assert.equal(accounting.unprocessedObservedCount, 1);
  assert.equal(accounting.unreadInput, 'unknown');
}

// Stop before requesting more records after reaching the configured SDF cap.
{
  const requested = [];
  const outcome = await runSdfBatches({text: '', signal: new AbortController().signal, owns: () => true, batchSize: 2, maxRecords: 3,
    readBatch: async (_, offset, size) => {
      requested.push(size);
      return {schema_version: 1, operation: 'sdf_records_batch', status: 'partial', offset, next_offset: offset + size, record_count: size,
        records: Array.from({length: size}, (_, i) => ({input_index: offset + i, status: 'accepted', record: {name: '', smiles: 'C'}}))};
    },
    analyzeBatch: async (entries) => entries.map((entry) => ({index: entry.input_index, status: 'ok'})),
    onBatch: () => {}, yieldControl: async () => {}});
  assert.deepEqual(requested, [2, 1]);
  assert.equal(outcome.status, 'client_record_cap');
  assert.equal(outcome.offset, 3);
}
{
  const outcome = await runSdfBatches({text: '', signal: new AbortController().signal, owns: () => true, batchSize: 2, maxRecords: 1,
    readBatch: async (_, offset, size) => ({schema_version: 1, operation: 'sdf_records_batch', status: 'complete', offset, next_offset: offset + size, record_count: size,
      records: [{input_index: offset, status: 'accepted', record: {name: '', smiles: 'C'}}]}),
    analyzeBatch: async () => [{index: 0, status: 'ok'}], onBatch: () => {}, yieldControl: async () => {}});
  assert.equal(outcome.status, 'complete');
}

{
  const source = {input_index: 4, status: 'accepted', record: {name: 'ethanol', smiles: 'CCO', properties: {ID: 'A-1', Notes: 'line one\nline two'}}};
  assert.deepEqual(sdfEntryToRawRecord(source), {index: 4, name: 'ethanol', smiles: 'CCO', sourceProperties: {ID: 'A-1', Notes: 'line one\nline two'}, sourceStereoDiagnostics: null});
}

{
  const properties = {ID: 'x,1', Note: 'line one\n"quoted"', Formula: '=1+2'};
  const rows = parseCsvText(exportToCsv([makeRecord({sourceProperties: properties})]));
  const column = rows[0].indexOf('source_properties_json');
  assert.ok(column >= 0);
  assert.deepEqual(JSON.parse(rows[1][column]), properties);
  const noProperties = parseCsvText(exportToCsv([makeRecord({sourceProperties: null})]));
  assert.equal(noProperties[1][column], '');
}

{
  const diagnostics = [{atom_idx: 3, reason: 'contradictory_wedges'}];
  const raw = sdfEntryToRawRecord({input_index: 1, status: 'accepted', record: {name: '', smiles: 'C', stereo_diagnostics: diagnostics}});
  assert.deepEqual(raw.sourceStereoDiagnostics, diagnostics);
  const rows = parseCsvText(exportToCsv([makeRecord({sourceStereoDiagnostics: diagnostics})]));
  assert.deepEqual(JSON.parse(rows[1][rows[0].indexOf('source_stereo_diagnostics_json')]), diagnostics);
}

{
  assert.equal(countSdfStereoWarnings([{sourceStereoDiagnostics: [{atom_idx: 0, reason: 'degenerate_geometry'}, {atom_idx: 1, reason: 'missing_coordinate'}]}, {sourceStereoDiagnostics: []}, {}, {sourceStereoDiagnostics: [{atom_idx: 2, reason: 'unsupported_coordination'}]}]), 2);
}

{
  const records = [makeRecord({index: 0, sourceStereoDiagnostics: []}),
    makeRecord({index: 1, sourceStereoDiagnostics: [{atom_idx: 1, reason: 'missing_coordinate'}]}),
    makeRecord({index: 2}),
    makeRecord({index: 3, status: 'error', sourceStereoDiagnostics: [{atom_idx: 0, reason: 'degenerate_geometry'}]})];
  assert.deepEqual(applyFilters(records, {stereoWarningsOnly: true}).map((r) => r.index), [1, 3]);
  assert.deepEqual(applyFilters(records, {stereoWarningsOnly: true, validOnly: true}).map((r) => r.index), [1]);
  assert.equal(applyFilters(records, {}).length, 4);
}

{
  const session = createSdfSession();
  assert.throws(() => session.get(1), /unavailable/);
  assert.throws(() => session.open(-1, 'bad'), /Invalid/);
  session.open(1, 'old');
  assert.equal(session.get(1), 'old');
  session.open(2, 'new');
  session.close(1); // A stale completion must not erase the new import.
  assert.equal(session.get(2), 'new');
  assert.throws(() => session.get(1), /unavailable/);
  session.close(2);
  assert.throws(() => session.get(2), /unavailable/);
}

// Keep the additional reliability regressions in the existing fast CI step.
await import('./reliability.test.mjs');
