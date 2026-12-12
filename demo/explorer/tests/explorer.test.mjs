// Plain node:assert unit tests for the Local Compound Explorer's pure
// functions -- same lightweight convention as
// crates/chematic-wasm/tests/*.test.mjs (no test framework).
//
// Run: node demo/explorer/tests/explorer.test.mjs

import assert from "node:assert/strict";
import path from "node:path";
import { fileURLToPath } from "node:url";

const __dirname = path.dirname(fileURLToPath(import.meta.url));

const { CsvStreamParser, parseCsvText, detectColumns, csvRowsToRawRecords, csvRowToRawRecord, parseSmiFileText, sdfEntryToRawRecord } =
  await import(path.join(__dirname, "..", "parser.js"));
const { createSdfSession } = await import(path.join(__dirname, "..", "sdf-session.js"));
const { validateSdfBatch, runSdfBatches, countSdfStereoWarnings } = await import(path.join(__dirname, "..", "sdf-batch.js"));
const { applyFilters, buildComparator, matchesFreeText } =
  await import(path.join(__dirname, "..", "table.js"));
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
    { smiles: "CCO", name: "ethanol" },
    { smiles: "c1ccccc1", name: "benzene" },
    { smiles: "CC(=O)O", name: "" },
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
  assert.deepEqual(applyFilters(records, { text: "B" }).map((r) => r.index), [1]);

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
      index: 0, name: "Caffeine", inputSmiles: "Cn1cnc2c1c(=O)n(C)c(=O)n2C", canonicalSmiles: "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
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

  const row1 = lines[2].split(",");
  assert.equal(row1[1], "Bad");
  assert.equal(row1[14], ""); // similarity empty when null
  assert.equal(row1[15], "error"); // parse_status
  assert.equal(row1[16], "unexpected char"); // error
}
console.log("exportToCsv: all assertions passed");

console.log("\nexplorer.test.mjs: all assertions passed");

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
