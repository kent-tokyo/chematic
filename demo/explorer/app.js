import { applyPainsResults } from "./pains-results.js";
import { loadLiteWasm, loadFullWasm } from "./wasm-loader.js";
import { createCsvDecoder, CsvSyntaxError, CsvStreamParser, parseCsvText, detectColumns, csvRowsToRawRecords, csvRowsFromColumnChoice, csvRowToRawRecord, parseSmiFileText, sdfEntryToRawRecord } from "./parser.js";
import { applyFilters, buildComparator, renderTable } from "./table.js";
import { exportToCsv, downloadCsv } from "./export.js";
import { awaitOwned, SUPERSEDED, trackReaderCancellation } from "./import-ownership.js";
import { runImportChunks, validateImportResponse } from "./import-chunks.js";
import { createWorkerBroker } from "./worker-broker.js";
import { scoreSimilarity, formatSimilarityOutcome } from "./similarity.js";
import { runSdfBatches, countSdfStereoWarnings } from "./sdf-batch.js";
import { runSmiStream } from "./smi-stream.js";
import {
  formatBatchOutcome,
  formatStreamingBatchOutcome,
  summarizeKnownLengthBatch,
  summarizeStreamingBatch,
} from "./batch-accounting.js";

// 100 records keeps the Worker message overhead bounded at the workflow
// cap while still yielding to the event loop between batches. Individual
// records are small, bounded WASM operations; this is not a hidden unbounded
// batch size.
const CHUNK_SIZE = 100;
const SDF_BATCH_SIZE = 64;
// Keep the complete analysed record set available for filtering, search, and
// export, while MAX_RENDERED_ROWS bounds the DOM. This is a product workflow
// bound, separate from the much smaller per-call WASM API bounds.
const HARD_RECORD_CAP = 100_000;
const SMALL_INPUT_RENDER_PROGRESS_STRIDE = 500;
const LARGE_INPUT_RENDER_PROGRESS_STRIDE = 5_000;
const MAX_RENDERED_ROWS = 250;

// --- WASM bindings, populated by initWasm() ---
let parseSmiles, tanimotoSmiles, depictSvgOpts, DepictOptions;
let wasmReady = false;
let fullWasmReady = false;
let previewEnabled = false;
let detailGeneration = 0;
let painsRun = 0;
let similarityRun = 0;
let analysisBroker = null;
// A Worker request cannot be preempted once posted.  This monotonically
// increasing generation prevents its late response from changing a newer
// import after cancellation or replacement.
let activeImportGeneration = 0;

const state = {
  records: [], // CompoundRecord[]
  filters: {},
  sort: { key: "inputOrder", dir: "asc" },
  referenceSmiles: null,
  similarityHasRun: false,
  // Last known-length import outcome.  Incomplete work retains its unprocessed
  // range instead of manufacturing skipped records or a successful summary.
  batchOutcome: null,
};

let currentAbortController = null;

function $(id) { return document.getElementById(id); }

function renderProgressStride(totalRecords) {
  return totalRecords > 10_000
    ? LARGE_INPUT_RENDER_PROGRESS_STRIDE
    : SMALL_INPUT_RENDER_PROGRESS_STRIDE;
}

function showStatus(message) {
  const el = $("explorer-status");
  if (el) el.textContent = message;
}

function showError(message) {
  const el = $("explorer-error");
  if (!el) return;
  el.textContent = message;
  el.classList.remove("hidden");
}

function clearError() {
  const el = $("explorer-error");
  if (el) el.classList.add("hidden");
}

async function initWasm() {
  try {
    const mod = await loadLiteWasm();
    parseSmiles = mod.parseSmiles;
    wasmReady = true;
  } catch (e) {
    // The loading overlay is a full-screen, high-z-index element that would
    // otherwise permanently hide this message behind "Loading chematic
    // (WASM)…" -- surface the failure where it's actually visible.
    const overlay = $("loading-overlay");
    if (overlay) overlay.textContent = "Failed to load chematic (WASM): " + String(e);
    showStatus("WASM failed to load: " + String(e));
    throw e;
  }
}

async function ensureFullWasm() {
  const mod = await loadFullWasm();
  parseSmiles = mod.parse_smiles;
  tanimotoSmiles = mod.tanimoto_smiles;
  depictSvgOpts = (mol, opts) => (opts ? mol.depict_svg_opts(opts) : mol.depict_svg());
  DepictOptions = mod.DepictOptions;
  fullWasmReady = true;
  return mod;
}

// ---------------------------------------------------------------------------
// Worker transport. The main thread owns the display-only WASM module while
// parsing and descriptor work runs in a separately initialized Worker.
// ---------------------------------------------------------------------------

function workerRequest(type, payload = {}) {
  return analysisBroker ? analysisBroker.request(type, payload)
    : Promise.reject(new Error("Explorer Worker is unavailable."));
}

function closeAnalysisWorker() {
  if (!analysisBroker) return;
  analysisBroker.close();
  analysisBroker = null;
}

async function initAnalysisWorker() {
  if (typeof Worker === "undefined") throw new Error("Web Worker is unavailable in this browser.");
  const worker = new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
  const broker = createWorkerBroker(worker);
  analysisBroker = broker;
  worker.onmessage = ({ data }) => broker.receive(data);
  const failWorker = (message) => {
    broker.close(new Error(message));
    if (analysisBroker === broker) analysisBroker = null;
  };
  worker.onerror = (event) => failWorker(event.message || "Explorer Worker failed.");
  worker.onmessageerror = () => failWorker("Explorer Worker returned an unreadable message.");
  try {
    await broker.request("init");
  } catch (error) {
    broker.close(error instanceof Error ? error : new Error(String(error)));
    if (analysisBroker === broker) analysisBroker = null;
    throw error;
  }
  document.documentElement.dataset.explorerAnalysis = "worker";
}

async function parseChunkInWorker(records, startIndex) {
  const response = await workerRequest("parse", { records, startIndex });
  return response.records;
}

async function readSdfBatchInWorker(session, offset, batchSize) {
  const response = await workerRequest("sdf-batch", { session, offset, batchSize });
  return response.batch;
}

// ---------------------------------------------------------------------------
// Chunked processing driver (progress + cancel, never blocks the main thread)
// ---------------------------------------------------------------------------

function resetSimilarityControls() {
  similarityRun++;
  state.referenceSmiles = null;
  state.similarityHasRun = false;
  const sort = $("explorer-sort-key");
  if (sort?.value === "similarity") sort.value = "inputOrder";
  const similarityOption = sort?.querySelector('option[value="similarity"]');
  if (similarityOption) similarityOption.disabled = true;
  const similarityFilter = $("explorer-filter-similarity-row");
  if (similarityFilter) similarityFilter.style.display = "none";
  const similarityMin = $("explorer-filter-similarity-min");
  if (similarityMin) similarityMin.value = "";
}

async function processRawRecords(rawRecords) {
  $("explorer-detail")?.classList.add("hidden");
  resetSimilarityControls();
  clearError();
  if (currentAbortController) currentAbortController.abort();
  const controller = new AbortController();
  currentAbortController = controller;
  const importGeneration = ++activeImportGeneration;

  const truncated = rawRecords.length > HARD_RECORD_CAP;
  const toProcess = truncated ? rawRecords.slice(0, HARD_RECORD_CAP) : rawRecords;
  const progressStride = renderProgressStride(toProcess.length);
  if (truncated) {
    showStatus(`Showing the first ${HARD_RECORD_CAP} of ${rawRecords.length} records (client-side display cap).`);
  }

  state.records = [];
  state.batchOutcome = null;
  $("explorer-cancel")?.classList.remove("hidden");

  const owns = () => importGeneration === activeImportGeneration && controller === currentAbortController;
  const run = await runImportChunks({
    rows: toProcess, chunkSize: CHUNK_SIZE, signal: controller.signal, owns,
    parse: parseChunkInWorker,
    onBatch: (records) => {
      state.records.push(...records);
      const processed = state.records.length;
      if (!truncated) showStatus(`Parsing… ${processed}/${toProcess.length}`);
      if (processed % progressStride === 0 || processed === toProcess.length) renderAll();
    },
    yieldControl: () => new Promise((resolve) => setTimeout(resolve, 0)),
  });
  if (!owns() || run.status === "superseded") return;
  const terminalReason = run.status === "complete"
    ? (truncated ? "client_record_cap" : null) : run.status;

  const outcome = summarizeKnownLengthBatch({
    inputCount: rawRecords.length,
    completedCount: state.records.length,
    terminalReason,
  });
  state.batchOutcome = outcome;
  const okCount = state.records.filter((r) => r.status === "ok").length;
  showStatus(formatBatchOutcome(outcome, {
    acceptedCount: okCount,
    rejectedCount: state.records.length - okCount,
  }));
  if (run.status === "worker_failure") showError(`Worker failed: ${run.error}`);
  $("explorer-cancel")?.classList.add("hidden");
}

// ---------------------------------------------------------------------------
// Similarity search
// ---------------------------------------------------------------------------

async function runSimilaritySearch(referenceSmiles) {
  const intent = ++similarityRun;
  clearError();
  try { await ensureFullWasm(); }
  catch (error) { if (intent === similarityRun) showError(`Could not load similarity search: ${String(error)}`); return; }
  if (intent !== similarityRun) return;
  try {
    const mol = parseSmiles(referenceSmiles);
    mol.free();
  } catch (err) {
    showError("Invalid reference SMILES: " + (typeof err === "string" ? err : String(err)));
    return;
  }

  if (currentAbortController) currentAbortController.abort();
  const controller = new AbortController();
  currentAbortController = controller;

  for (const r of state.records) { r.similarity = null; r.similarityError = null; }
  state.similarityHasRun = false;
  state.referenceSmiles = referenceSmiles;
  const minFilter = $("explorer-filter-similarity-min");
  if (minFilter) minFilter.value = "";
  const filterRow = $("explorer-filter-similarity-row");
  if (filterRow) filterRow.style.display = "none";
  const sortControl = $("explorer-sort-key");
  if (sortControl?.value === "similarity") sortControl.value = "inputOrder";
  const similarityOption = sortControl?.querySelector('option[value="similarity"]');
  if (similarityOption) similarityOption.disabled = true;
  renderAll();

  const okRecords = state.records.filter((r) => r.status === "ok");
  $("explorer-cancel")?.classList.remove("hidden");

  let failed = 0;
  let processed = 0;
  for (let start = 0; start < okRecords.length; start += CHUNK_SIZE) {
    if (controller.signal.aborted) break;
    const chunk = okRecords.slice(start, start + CHUNK_SIZE);
    for (const record of chunk) {
      if (!scoreSimilarity(record, referenceSmiles, tanimotoSmiles)) failed += 1;
    }
    processed += chunk.length;
    showStatus(`Computing similarity… ${processed}/${okRecords.length}`);
    renderAll();
    await new Promise((resolve) => setTimeout(resolve, 0));
  }

  // A newer import or search owns the cancel button and status now.
  // A newer import or search owns the controls and status.
  if (controller !== currentAbortController) return;
  if (!controller.signal.aborted) {
    state.similarityHasRun = true;
    showStatus(formatSimilarityOutcome(processed, okRecords.length, failed, false));
    const sortSelect = $("explorer-sort-key");
    if (sortSelect) {
      const opt = sortSelect.querySelector('option[value="similarity"]');
      if (opt) opt.disabled = false;
    }
    const simFilter = $("explorer-filter-similarity-row");
    if (simFilter) simFilter.style.display = "";
  } else {
    showStatus(formatSimilarityOutcome(processed, okRecords.length, failed, true));
  }
  $("explorer-cancel")?.classList.add("hidden");
}

// Re-run parse/descriptor work for failed SMILES without discarding their
// original order, names, or source text. This is useful after a transient
// Worker failure; malformed SDF source records intentionally remain evidence
// rows and are not offered for retry because they have no SMILES payload.
async function retryFailedSmiles() {
  const retryable = state.records.filter(
    (record) => record.status === "error" && Boolean(record.inputSmiles?.trim())
  );
  if (retryable.length === 0) {
    showStatus("No failed SMILES rows can be retried. SDF source rejections are preserved as evidence.");
    return;
  }

  clearError();
  if (currentAbortController) currentAbortController.abort();
  const controller = new AbortController();
  currentAbortController = controller;
  const positions = new Map(state.records.map((record, position) => [record.index, position]));
  const owns = () => controller === currentAbortController;
  let recovered = 0;

  resetSimilarityControls();
  $("explorer-cancel")?.classList.remove("hidden");

  const rows = retryable.map((record) => ({
    index: record.index, sourceLine: record.sourceLine, name: record.name, smiles: record.inputSmiles,
    sourceProperties: record.sourceProperties, sourceStereoDiagnostics: record.sourceStereoDiagnostics,
  }));
  try {
    const run = await runImportChunks({
      rows, chunkSize: CHUNK_SIZE, signal: controller.signal, owns, parse: parseChunkInWorker,
      onBatch: (replacements) => {
        for (const replacement of replacements) {
          const position = positions.get(replacement.index);
          if (position === undefined) continue;
          if (replacement.status === "ok") recovered += 1;
          state.records[position] = replacement;
        }
        showStatus(`Retrying failed SMILES… ${recovered} recovered so far.`);
        renderAll();
      },
      yieldControl: () => new Promise((resolve) => setTimeout(resolve, 0)),
    });
    if (!owns() || run.status === "superseded") return;
    if (run.status === "complete") {
      showStatus(`Retry complete: ${recovered} recovered; ${retryable.length - recovered} still failed.`);
    } else {
      showStatus(`Retry ${run.status === "cancelled" ? "cancelled" : "incomplete"} after ${run.processed}/${retryable.length} failed SMILES rows.`);
      if (run.status === "worker_failure") showError(`Worker failed: ${run.error}`);
    }
  } finally {
    if (owns()) $("explorer-cancel")?.classList.add("hidden");
  }
}

// ---------------------------------------------------------------------------
// Rendering
// ---------------------------------------------------------------------------

function readFiltersFromForm() {
  const val = (id) => {
    const el = $(id);
    if (!el) return "";
    return el.type === "checkbox" ? el.checked : el.value;
  };
  return {
    text: val("explorer-filter-text"),
    validOnly: val("explorer-filter-valid-only"),
    stereoWarningsOnly: val("explorer-filter-stereo-warning"),
    lipinskiPass: val("explorer-filter-lipinski"),
    painsPass: val("explorer-filter-pains"),
    mwMin: val("explorer-filter-mw-min"),
    mwMax: val("explorer-filter-mw-max"),
    logpMin: val("explorer-filter-logp-min"),
    logpMax: val("explorer-filter-logp-max"),
    tpsaMin: val("explorer-filter-tpsa-min"),
    tpsaMax: val("explorer-filter-tpsa-max"),
    qedMin: val("explorer-filter-qed-min"),
    similarityMin: val("explorer-filter-similarity-min"),
  };
}

function renderAll() {
  state.filters = readFiltersFromForm();
  const sortKeyEl = $("explorer-sort-key");
  const sortDirEl = $("explorer-sort-dir");
  if (sortKeyEl) state.sort.key = sortKeyEl.value;
  if (sortDirEl) state.sort.dir = sortDirEl.value;

  const visible = applyFilters(state.records, state.filters)
    .slice()
    .sort(buildComparator(state.sort.key, state.sort.dir));

  const countEl = $("explorer-result-count");
  if (countEl) {
    const rendered = Math.min(visible.length, MAX_RENDERED_ROWS);
    countEl.textContent = rendered === visible.length
      ? `${visible.length} of ${state.records.length} shown`
      : `${rendered} rendered of ${visible.length} matching (${state.records.length} loaded)`;
  }

  const warning = $("explorer-stereo-warning");
  if (warning) {
    const count = countSdfStereoWarnings(state.records);
    warning.classList.toggle("hidden", count === 0);
    warning.textContent = count ? `${count} loaded record${count === 1 ? " has" : "s have"} SDF stereochemistry warnings. Use the warning filter to inspect them.` : "";
  }

  const retryButton = $("explorer-btn-retry-failed");
  if (retryButton) {
    const retryable = state.records.some(
      (record) => record.status === "error" && Boolean(record.inputSmiles?.trim())
    );
    retryButton.classList.toggle("hidden", !retryable);
  }

  const emptyEl = $("explorer-empty-filter");
  if (emptyEl) emptyEl.classList.toggle("hidden", visible.length !== 0 || state.records.length === 0);

  const tbody = $("explorer-tbody");
  if (!tbody) return;
  renderTable(
    tbody,
    visible.slice(0, MAX_RENDERED_ROWS),
    (canonicalSmiles) => {
      if (!previewEnabled || !fullWasmReady) return '';
      let mol = null;
      try {
        mol = parseSmiles(canonicalSmiles);
        const opts = new DepictOptions();
        opts.set_width(160);
        opts.set_height(120);
        const svg = depictSvgOpts(mol, opts);
        opts.free();
        return svg;
      } finally {
        if (mol) mol.free();
      }
    },
    showDetail
  );
}

async function showDetail(record) {
  const token = ++detailGeneration;
  const panel = $("explorer-detail");
  if (!panel) return;
  panel.classList.remove("hidden");

  $("explorer-detail-name").textContent = record.name;
  $("explorer-detail-smiles").textContent = record.canonicalSmiles || record.inputSmiles;

  const svgWrap = $("explorer-detail-svg");
  svgWrap.textContent = "";
  if (record.status === "ok") {
    let mol = null;
    try {
      await ensureFullWasm();
      if (token !== detailGeneration || panel.classList.contains("hidden")) return;
      mol = parseSmiles(record.canonicalSmiles);
      const opts = new DepictOptions();
      opts.set_width(320);
      opts.set_height(240);
      const svgString = depictSvgOpts(mol, opts);
      opts.free();
      const doc = new DOMParser().parseFromString(svgString, "image/svg+xml");
      if (!doc.querySelector("parsererror")) svgWrap.appendChild(doc.documentElement);
    } catch (_) {
      // leave blank on depiction failure
    } finally {
      if (mol) mol.free();
    }
  }

  const descList = $("explorer-detail-descriptors");
  descList.textContent = "";
  if (record.sourceLine != null) {
    const dt = document.createElement("dt"); dt.textContent = "Source line";
    const dd = document.createElement("dd"); dd.textContent = String(record.sourceLine);
    descList.appendChild(dt); descList.appendChild(dd);
  }
  for (const diagnostic of record.sourceStereoDiagnostics || []) {
    const dt = document.createElement("dt"); dt.textContent = "SDF stereo warning";
    const dd = document.createElement("dd");
    dd.textContent = `Atom index ${diagnostic.atom_idx}: ${diagnostic.reason}`;
    descList.appendChild(dt); descList.appendChild(dd);
  }
  for (const [key, value] of Object.entries(record.sourceProperties || {})) {
    const dt = document.createElement("dt"); dt.textContent = key;
    const dd = document.createElement("dd"); dd.textContent = value;
    dd.style.whiteSpace = "pre-wrap";
    descList.appendChild(dt); descList.appendChild(dd);
  }
  if (record.status === "ok") {
    const d = record.descriptors;
    const rows = [
      ["MW", d.mw.toFixed(2)], ["LogP", d.logP.toFixed(2)], ["TPSA", d.tpsa.toFixed(1)],
      ["HBD", d.hbd], ["HBA", d.hba], ["Rotatable bonds", d.rotatableBonds], ["QED", d.qed.toFixed(2)],
      ["Lipinski", d.lipinskiPasses ? "Pass" : "Fail"],
      ["PAINS", d.painsPasses == null ? (record.painsError || "Not checked") : d.painsPasses ? "Pass" : `Fail (${record.painsAlerts.join(", ")})`],
      ["Similarity", record.similarity === null ? (record.similarityError || "—") : record.similarity.toFixed(3) + " (ECFP4, radius 2, 2048 bits)"],
    ];
    for (const [k, v] of rows) {
      const dt = document.createElement("dt"); dt.textContent = k;
      const dd = document.createElement("dd"); dd.textContent = String(v);
      descList.appendChild(dt); descList.appendChild(dd);
    }
  } else {
    const dt = document.createElement("dt"); dt.textContent = "Error";
    const dd = document.createElement("dd"); dd.textContent = record.errorMessage;
    descList.appendChild(dt); descList.appendChild(dd);
  }
}

// ---------------------------------------------------------------------------
// Input handlers
// ---------------------------------------------------------------------------

function clearColumnPicker() {
  const picker = $("explorer-column-picker");
  if (!picker) return;
  picker.classList.add("hidden");
  picker._rows = null;
  delete picker.dataset.pendingRows;
}

async function loadSampleDataset() {
  clearColumnPicker();
  if (currentAbortController) currentAbortController.abort();
  const controller = new AbortController();
  currentAbortController = controller;
  const generation = ++activeImportGeneration;
  const owns = () => generation === activeImportGeneration && controller === currentAbortController;
  try {
    const response = await awaitOwned(fetch("./sample.csv", {signal: controller.signal}), owns);
    if (response === SUPERSEDED || controller.signal.aborted) return;
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    const text = await awaitOwned(response.text(), owns);
    if (text === SUPERSEDED || controller.signal.aborted) return;
    const rows = parseCsvText(text);
    if (rows.length === 0) throw new Error("Sample CSV is empty");
    const { smilesCol, nameCol } = detectColumns(rows[0]);
    if (smilesCol === null) throw new Error("Sample CSV has no SMILES column");
    await processRawRecords(csvRowsToRawRecords(rows, smilesCol, nameCol));
  } catch (error) {
    if (owns() && !controller.signal.aborted) showError("Failed to load sample: " + String(error));
  }
}

function loadPastedSmiles(text) {
  clearColumnPicker();
  const records = parseSmiFileText(text);
  if (records.length === 0) { showError("No SMILES found in the pasted text."); return; }
  processRawRecords(records);
}

function loadCsvText(text) {
  let rows;
  try {
    rows = parseCsvText(text);
  } catch (error) {
    showError("Failed to read CSV: " + (typeof error === "string" ? error : String(error)));
    return;
  }
  if (rows.length === 0) { showError("Empty CSV file."); return; }
  const { smilesCol, nameCol } = detectColumns(rows[0]);
  if (smilesCol === null) {
    showColumnPicker(rows);
    return;
  }
  processRawRecords(csvRowsToRawRecords(rows, smilesCol, nameCol));
}

// Manual column selection and browsers without streams must enforce the same
// UTF-8 validation as the incremental path. File.text() replaces bad bytes.
async function readCsvTextStrict(file, owns) {
  const bytes = await awaitOwned(file.arrayBuffer(), owns);
  return bytes === SUPERSEDED ? SUPERSEDED : createCsvDecoder()(bytes, true);
}

async function loadCsvFile(file) {
  if (currentAbortController) currentAbortController.abort();
  const controller = new AbortController();
  currentAbortController = controller;
  const generation = ++activeImportGeneration;
  const owns = () => generation === activeImportGeneration && controller === currentAbortController;
  // The normal auto-detected CSV path is streaming: rows are sent to the Worker
  // in bounded chunks and the whole input is never copied into one JS string.
  // A file with an unknown SMILES column deliberately falls back to the existing
  // manual-picker path, where retaining rows is necessary for the user to choose.
  if (typeof file.stream !== "function") {
    // Older browsers keep the historical, bounded-by-workflow fallback instead
    // of failing an otherwise valid local CSV import.
    try {
      const text = await readCsvTextStrict(file, owns);
      if (text !== SUPERSEDED && !controller.signal.aborted) loadCsvText(text);
    } catch (error) {
      if (owns() && !controller.signal.aborted) showError("Failed to read CSV: " + String(error));
    }
    return;
  }
  let reader;
  try {
    reader = file.stream().getReader();
  } catch (error) {
    if (owns() && !controller.signal.aborted) showError("Failed to read CSV: " + String(error));
    return;
  }
  const readerCancellation = trackReaderCancellation(reader, controller.signal);
  const decodeCsv = createCsvDecoder();
  const csv = new CsvStreamParser();
  let header = null;
  let smilesCol = null;
  let nameCol = null;
  let pending = [];
  let processed = 0;
  // Count nonblank data rows, including missing SMILES and pending rows,
  // so import errors and cancellation remain visible in accounting.
  let observedInputCount = 0;
  let sawDataRow = false;
  let truncated = false;
  let streamComplete = false;
  let terminalReason = null;
  let phase = "read";
  let started = false;

  const start = () => {
    $("explorer-detail")?.classList.add("hidden");
    resetSimilarityControls();
    started = true;
    state.records = [];
    state.batchOutcome = null;
    clearError();
    renderAll();
    $("explorer-cancel")?.classList.remove("hidden");
  };
  const flush = async () => {
    if (!owns() || controller.signal.aborted || pending.length === 0) return;
    const chunk = pending;
    pending = [];
    phase = "worker";
    const records = await awaitOwned(parseChunkInWorker(chunk, processed), owns);
    if (records === SUPERSEDED || controller.signal.aborted) return;
    validateImportResponse(chunk, processed, records);
    phase = "read";
    state.records.push(...records);
    processed += records.length;
    showStatus(`Reading CSV… ${processed} molecule${processed === 1 ? "" : "s"} analysed.`);
    if (processed % renderProgressStride(processed) === 0) renderAll();
    await new Promise((resolve) => setTimeout(resolve, 0));
  };
  const consumeRows = async (rows) => {
    for (const row of rows) {
      if (header === null) {
        header = row;
        ({ smilesCol, nameCol } = detectColumns(header));
        if (smilesCol === null) return false;
        start();
        continue;
      }
      const record = csvRowToRawRecord(row, smilesCol, nameCol);
      if (!record) continue;
      sawDataRow = true;
      if (processed + pending.length >= HARD_RECORD_CAP) {
        truncated = true;
        terminalReason = "client_record_cap";
        return true;
      }
      pending.push(record);
      observedInputCount += 1;
      if (pending.length >= CHUNK_SIZE) await flush();
      if (!owns() || controller.signal.aborted) return true;
    }
    return true;
  };

  try {
    for (;;) {
      const next = await awaitOwned(reader.read(), owns);
      if (next === SUPERSEDED) { readerCancellation.cancel(); return; }
      const { value, done } = next;
      const text = decodeCsv(value, done);
      const accepted = await consumeRows(csv.push(text));
      if (!owns()) { readerCancellation.cancel(); return; }
      if (header !== null && smilesCol === null) {
        readerCancellation.cancel();
        // Preserve the manual-column-picker behavior only when auto-detection
        // cannot decide the schema. It is intentionally not the large-file path.
        const fallback = await readCsvTextStrict(file, owns);
        if (fallback !== SUPERSEDED && !controller.signal.aborted) loadCsvText(fallback);
        return;
      }
      if (!accepted || truncated || controller?.signal.aborted || done) break;
    }
    if (!truncated && !controller?.signal.aborted) {
      await consumeRows(csv.finish());
      streamComplete = !truncated && !controller?.signal.aborted;
    }
    if (!owns()) return;
    if (header === null || !sawDataRow) {
      if (controller.signal.aborted) showStatus("CSV import cancelled before data was processed.");
      else showError("Empty CSV file.");
      return;
    }
    if (!controller.signal.aborted) await flush();
    if (!owns()) return;
    if (controller.signal.aborted) terminalReason = "cancelled";
    renderAll();
    const failures = state.records.filter((record) => record.status !== "ok").length;
    const outcome = summarizeStreamingBatch({
      observedInputCount,
      completedCount: state.records.length,
      streamComplete,
      terminalReason: streamComplete ? null : terminalReason || "cancelled",
    });
    state.batchOutcome = outcome;
    showStatus(formatStreamingBatchOutcome(outcome, {
      acceptedCount: state.records.length - failures,
      rejectedCount: failures,
    }));
  } catch (error) {
    if (owns() && !controller.signal.aborted) {
      // Rows fully tokenized before the malformed record are valid input even
      // when they were in the same byte chunk as the syntax error.
      if (error instanceof CsvSyntaxError) {
        try {
          await consumeRows(error.completedRows);
          if (owns() && !controller.signal.aborted) await flush();
        } catch (flushError) { error = flushError; }
      }
      if (!owns() || controller.signal.aborted) return;
      if (started) {
        const reason = error instanceof CsvSyntaxError ? "csv_syntax" : (phase === "worker" ? "worker_failure" : "file_read_failure");
        const failures = state.records.filter((record) => record.status !== "ok").length;
        const outcome = summarizeStreamingBatch({
          observedInputCount, completedCount: state.records.length, streamComplete: false, terminalReason: reason,
        });
        state.batchOutcome = outcome;
        renderAll();
        showStatus(formatStreamingBatchOutcome(outcome, {
          acceptedCount: state.records.length - failures, rejectedCount: failures,
        }));
      }
      showError("Failed to read CSV: " + (typeof error === "string" ? error : String(error)));
    }
  } finally {
    if (!streamComplete) readerCancellation.cancel();
    readerCancellation.dispose();
    if (owns()) $("explorer-cancel")?.classList.add("hidden");
  }
}

function showColumnPicker(rows) {
  const picker = $("explorer-column-picker");
  if (!picker) { showError("Could not detect a SMILES column, and no column picker is available."); return; }
  const select = $("explorer-column-picker-select");
  select.textContent = "";
  rows[0].forEach((header, i) => {
    const opt = document.createElement("option");
    opt.value = String(i);
    opt.textContent = header ? `${header} (column ${i + 1})` : `(column ${i + 1})`;
    select.appendChild(opt);
  });
  picker.classList.remove("hidden");
  picker.dataset.pendingRows = "true";
  picker._rows = rows;
}

async function loadSdfText(text) {
  $("explorer-detail")?.classList.add("hidden");
  resetSimilarityControls();
  clearError();
  if (currentAbortController) currentAbortController.abort();
  const controller = new AbortController();
  currentAbortController = controller;
  const generation = ++activeImportGeneration;
  const owns = () => generation === activeImportGeneration && controller === currentAbortController;
  state.records = [];
  state.batchOutcome = null;
  $("explorer-cancel")?.classList.remove("hidden");
  try {
    // Send the file to the Worker once. Later batches reference this import's
    // session ID instead of cloning the entire file on every request.
    await workerRequest("sdf-open", {session: generation, sdf: text});
    if (!owns()) return;
    const outcome = await runSdfBatches({
      text: "", signal: controller.signal, owns, batchSize: SDF_BATCH_SIZE, maxRecords: HARD_RECORD_CAP,
      readBatch: (_, offset, size) => readSdfBatchInWorker(generation, offset, size),
      analyzeBatch: (entries, offset) => parseChunkInWorker(entries.map(sdfEntryToRawRecord), offset),
      yieldControl: () => new Promise((resolve) => setTimeout(resolve, 0)),
      onBatch: (records, progress) => {
        state.records.push(...records);
        showStatus(`Reading SDF… ${progress.offset} records inspected; ${progress.accepted} loaded, ${progress.rejected} rejected.`);
        if (progress.offset % renderProgressStride(progress.offset) === 0 || progress.complete) renderAll();
      },
    });
    if (!owns()) return;
    if (outcome.status === "cancelled" || outcome.status === "client_record_cap") {
      const partial = summarizeStreamingBatch({observedInputCount: outcome.observed ?? outcome.offset,
        completedCount: state.records.length, streamComplete: false, terminalReason: outcome.status});
      state.batchOutcome = partial;
      renderAll();
      showStatus(formatStreamingBatchOutcome(partial, {acceptedCount: outcome.accepted, rejectedCount: outcome.rejected}));
    } else if (outcome.status === "complete") {
      showStatus(`${outcome.accepted} loaded, ${outcome.rejected} rejected from ${outcome.offset} SDF records.`);
    } else if (outcome.status === "worker_failure" || outcome.status === "invalid_manifest") {
      const partial = summarizeStreamingBatch({observedInputCount: outcome.observed,
        completedCount: state.records.length, streamComplete: false, terminalReason: outcome.status});
      state.batchOutcome = partial;
      renderAll();
      showStatus(formatStreamingBatchOutcome(partial, {acceptedCount: outcome.accepted, rejectedCount: outcome.rejected}));
      showError("Failed to read SDF: " + outcome.error);
    }
  } catch (error) {
    if (!owns()) return;
    state.records = [];
    renderAll();
    showError("Failed to read SDF: " + (typeof error === "string" ? error : String(error)));
  } finally {
    // A stale close is harmless: the Worker removes only a matching session.
    void workerRequest("sdf-close", {session: generation}).catch(() => {});
    if (owns()) $("explorer-cancel")?.classList.add("hidden");
  }
}

// Stream local SMILES files without first materializing all source rows.
async function loadSmiFile(file, controller, owns) {
  if (typeof file.stream !== "function") {
    try {
      const text = await readCsvTextStrict(file, owns);
      if (text !== SUPERSEDED && !controller.signal.aborted) loadPastedSmiles(text);
    } catch (error) {
      if (owns() && !controller.signal.aborted) showError("Failed to read SMILES: " + String(error));
    }
    return;
  }
  let reader;
  try { reader = file.stream().getReader(); }
  catch (error) {
    if (owns() && !controller.signal.aborted) showError("Failed to read SMILES: " + String(error));
    return;
  }
  $("explorer-detail")?.classList.add("hidden");
  resetSimilarityControls();
  clearError();
  state.records = [];
  state.batchOutcome = null;
  renderAll();
  $("explorer-cancel")?.classList.remove("hidden");
  try {
    const run = await runSmiStream({
      reader, signal: controller.signal, owns, parse: parseChunkInWorker,
      chunkSize: CHUNK_SIZE, maxRecords: HARD_RECORD_CAP,
      onBatch: (records) => {
        state.records.push(...records);
        const processed = state.records.length;
        showStatus(`Reading SMILES… ${processed} molecule${processed === 1 ? "" : "s"} analysed.`);
        if (processed % renderProgressStride(processed) === 0) renderAll();
      },
      yieldControl: () => new Promise((resolve) => setTimeout(resolve, 0)),
    });
    if (!owns() || run.status === "superseded") return;
    if (run.status === "complete" && run.observed === 0) {
      showError("No SMILES found in the file.");
      return;
    }
    const outcome = summarizeStreamingBatch({
      observedInputCount: run.observed, completedCount: state.records.length,
      streamComplete: run.streamComplete,
      terminalReason: run.streamComplete ? null : run.status,
    });
    state.batchOutcome = outcome;
    renderAll();
    const failed = state.records.filter((record) => record.status !== "ok").length;
    showStatus(formatStreamingBatchOutcome(outcome, {
      acceptedCount: state.records.length - failed, rejectedCount: failed,
    }));
    if (run.error) showError("Failed to read SMILES: " + run.error);
  } finally {
    if (owns()) $("explorer-cancel")?.classList.add("hidden");
  }
}

async function loadFile(file) {
  clearColumnPicker();
  if (currentAbortController) currentAbortController.abort();
  const controller = new AbortController();
  currentAbortController = controller;
  const generation = ++activeImportGeneration;
  const owns = () => generation === activeImportGeneration && controller === currentAbortController;
  const name = file.name.toLowerCase();
  if (name.endsWith(".csv")) {
    await loadCsvFile(file);
    return;
  }
  if (name.endsWith(".smi") || name.endsWith(".txt")) {
    await loadSmiFile(file, controller, owns);
    return;
  }
  try {
    const text = await awaitOwned(file.text(), owns);
    if (text === SUPERSEDED || controller.signal.aborted) return;
    if (name.endsWith(".sdf") || name.endsWith(".mol")) void loadSdfText(text);
    else loadCsvText(text); // best-effort default
  } catch (error) {
    if (owns() && !controller.signal.aborted) showError("Failed to read file: " + String(error));
  }
}

// ---------------------------------------------------------------------------
// Boot
// ---------------------------------------------------------------------------

async function runPains() {
  const run = ++painsRun;
  const generation = activeImportGeneration;
  const selected = state.records.filter(r => r.status === "ok" && r.descriptors.painsPasses == null);
  const button = $("explorer-btn-pains");
  if (button) button.disabled = true;
  try {
    for (let start = 0; start < selected.length; start += CHUNK_SIZE) {
      const chunk = selected.slice(start, start + CHUNK_SIZE);
      const response = await workerRequest("pains", { records: chunk.map(r => ({ index: r.index, smiles: r.inputSmiles })) });
      if (generation !== activeImportGeneration || run !== painsRun) return;
      applyPainsResults(chunk, response.records);
      showStatus(`Checking PAINS… ${Math.min(start + chunk.length, selected.length)}/${selected.length}`);
      renderAll();
      await new Promise(resolve => setTimeout(resolve, 0));
    }
    if (generation === activeImportGeneration && run === painsRun) {
      const errors = selected.filter(r => r.painsError).length;
      showStatus(`PAINS check finished. ${errors} record${errors === 1 ? '' : 's'} could not be checked.`);
    }
  } catch (error) {
    if (generation === activeImportGeneration && run === painsRun) showError(`PAINS check failed: ${String(error)}`);
  } finally {
    if (button && run === painsRun) button.disabled = false;
  }
}

function wireEvents() {
  $("explorer-btn-sample")?.addEventListener("click", () => loadSampleDataset());

  $("explorer-btn-parse-paste")?.addEventListener("click", () => {
    loadPastedSmiles($("explorer-paste-textarea").value);
  });

  const fileInput = $("explorer-file-input");
  $("explorer-btn-browse")?.addEventListener("click", () => fileInput.click());
  fileInput?.addEventListener("change", () => {
    if (fileInput.files[0]) void loadFile(fileInput.files[0]);
    fileInput.value = "";
  });

  const dropzone = $("explorer-dropzone");
  dropzone?.addEventListener("dragover", (e) => { e.preventDefault(); dropzone.classList.add("drag-over"); });
  dropzone?.addEventListener("dragleave", () => dropzone.classList.remove("drag-over"));
  dropzone?.addEventListener("drop", (e) => {
    e.preventDefault();
    dropzone.classList.remove("drag-over");
    const file = e.dataTransfer.files[0];
    if (file) void loadFile(file);
  });

  $("explorer-column-picker-confirm")?.addEventListener("click", () => {
    const picker = $("explorer-column-picker");
    const rows = picker._rows;
    if (!rows) return;
    const smilesCol = Number($("explorer-column-picker-select").value);
    clearColumnPicker();
    processRawRecords(csvRowsFromColumnChoice(rows, smilesCol));
  });

  for (const id of [
    "explorer-filter-text", "explorer-filter-valid-only", "explorer-filter-stereo-warning", "explorer-filter-lipinski", "explorer-filter-pains",
    "explorer-filter-mw-min", "explorer-filter-mw-max", "explorer-filter-logp-min", "explorer-filter-logp-max",
    "explorer-filter-tpsa-min", "explorer-filter-tpsa-max", "explorer-filter-qed-min", "explorer-filter-similarity-min",
    "explorer-sort-key", "explorer-sort-dir",
  ]) {
    $(id)?.addEventListener("input", () => renderAll());
    $(id)?.addEventListener("change", () => renderAll());
  }

  $("explorer-btn-reset-filters")?.addEventListener("click", () => {
    document.querySelectorAll("#explorer-filters input[type=text], #explorer-filters input[type=number]")
      .forEach((el) => { el.value = ""; });
    document.querySelectorAll("#explorer-filters input[type=checkbox]").forEach((el) => { el.checked = false; });
    renderAll();
  });

  $("explorer-btn-similarity")?.addEventListener("click", () => {
    const ref = $("explorer-reference-smiles").value.trim();
    if (!ref) { showError("Enter a reference SMILES first."); return; }
    runSimilaritySearch(ref);
  });

  $("explorer-btn-pains")?.addEventListener("click", () => { void runPains(); });
  $("explorer-filter-pains")?.addEventListener("change", (event) => { if (event.target.checked) void runPains(); });
  $("explorer-btn-previews")?.addEventListener("click", async () => {
    try { await ensureFullWasm(); previewEnabled = true; renderAll(); }
    catch (error) { showError(`Could not load structure previews: ${String(error)}`); }
  });
  $("explorer-btn-export")?.addEventListener("click", () => {
    const visible = applyFilters(state.records, state.filters)
      .slice()
      .sort(buildComparator(state.sort.key, state.sort.dir));
    downloadCsv("chematic-explorer-export.csv", exportToCsv(visible));
  });

  $("explorer-btn-retry-failed")?.addEventListener("click", () => {
    void retryFailedSmiles();
  });

  $("explorer-cancel")?.addEventListener("click", () => {
    if (currentAbortController) currentAbortController.abort();
  });

  $("explorer-detail-close")?.addEventListener("click", () => {
    detailGeneration++;
    $("explorer-detail")?.classList.add("hidden");
  });
}

(async () => {
  wireEvents();
  try {
    await Promise.all([initWasm(), initAnalysisWorker()]);
  } catch (e) {
    // initWasm already reports its own failure in the overlay.
    const overlay = $("loading-overlay");
    if (wasmReady && overlay) overlay.textContent = "Failed to start the analysis Worker: " + String(e);
    throw e;
  }
  // Hide the overlay only once the analysis Worker is ready too, so the page
  // never looks usable while parsing would still wait on Worker start-up.
  $("loading-overlay")?.classList.add("hidden");
  showStatus("Ready. Load the sample dataset, paste SMILES, or drop a CSV/SDF/.smi file.");
})();

window.addEventListener("pagehide", closeAnalysisWorker, { once: true });
