import { parseSmiFileText } from './parser.js';
import { awaitOwned, SUPERSEDED, trackReaderCancellation } from './import-ownership.js';
import { validateImportResponse } from './import-chunks.js';

export class SmiStreamError extends Error {
  constructor(message, line, completedRecords = []) {
    super(`${message} (line ${line})`);
    this.name = 'SmiStreamError';
    this.line = line;
    this.completedRecords = completedRecords;
  }
}

/** Incremental SMI tokenizer. Bounds count UTF-16 code units, not bytes. */
export class SmiStreamParser {
  constructor({ maxLineChars = 4 * 1024 * 1024, maxTotalChars = 256 * 1024 * 1024 } = {}) {
    for (const value of [maxLineChars, maxTotalChars]) {
      if (!Number.isSafeInteger(value) || value < 1) throw new RangeError('Invalid SMI limit.');
    }
    this.maxLineChars = maxLineChars;
    this.maxTotalChars = maxTotalChars;
    this.line = 1;
    this.total = 0;
    this.buffer = '';
    this.skipLf = false;
    this.closed = false;
  }
  endLine(records) {
    const parsed = parseSmiFileText(this.buffer);
    if (parsed.length) records.push({ ...parsed[0], sourceLine: this.line });
    this.buffer = '';
    this.line++;
  }
  push(text) {
    if (this.closed) throw new Error('SMI parser is closed.');
    if (typeof text !== 'string') throw new TypeError('SMI chunk must be text.');
    const records = [];
    for (const char of text) {
      this.total += char.length;
      if (this.total > this.maxTotalChars) {
        this.closed = true;
        throw new SmiStreamError('SMI input character limit exceeded', this.line, records);
      }
      if (this.skipLf) {
        this.skipLf = false;
        if (char === '\n') continue;
      }
      if (char === '\r' || char === '\n') {
        this.endLine(records);
        this.skipLf = char === '\r';
      } else {
        if (this.buffer.length + char.length > this.maxLineChars) {
          this.closed = true;
          throw new SmiStreamError('SMI line character limit exceeded', this.line, records);
        }
        this.buffer += char;
      }
    }
    return records;
  }
  finish() {
    if (this.closed) throw new Error('SMI parser is closed.');
    const records = [];
    if (this.buffer) this.endLine(records);
    this.closed = true;
    return records;
  }
}

/** Read and analyze SMI records in bounded Worker batches; never retain the file. */
export async function runSmiStream({ reader, signal, owns, parse, onBatch, yieldControl,
  chunkSize = 100, maxRecords = 100000, limits = {} }) {
  if (!Number.isSafeInteger(chunkSize) || chunkSize < 1 || chunkSize > 1024
      || !Number.isSafeInteger(maxRecords) || maxRecords < 1) throw new RangeError('Invalid SMI batch limits.');
  const tokenizer = new SmiStreamParser(limits);
  const decoder = new TextDecoder('utf-8', { fatal: true });
  const cancellation = trackReaderCancellation(reader, signal);
  let pending = [];
  let observed = 0;
  let processed = 0;
  let complete = false;
  let phase = 'file_read_failure';
  let status = null;
  let error = null;
  const stopped = () => !owns() ? 'superseded' : signal.aborted ? 'cancelled' : null;
  const flush = async () => {
    if (!pending.length || stopped()) return;
    const chunk = pending;
    pending = [];
    phase = 'worker_failure';
    const rows = await awaitOwned(parse(chunk, processed), owns);
    if (rows === SUPERSEDED || stopped()) return;
    validateImportResponse(chunk, processed, rows);
    onBatch(rows);
    processed += rows.length;
    phase = 'file_read_failure';
    await yieldControl();
  };
  const consume = async (records) => {
    for (const record of records) {
      if (stopped()) return false;
      observed++;
      if (observed > maxRecords) { status = 'client_record_cap'; return false; }
      pending.push(record);
      if (pending.length >= chunkSize) await flush();
    }
    return true;
  };
  try {
    while (!stopped() && !status) {
      const result = await awaitOwned(reader.read(), owns);
      if (result === SUPERSEDED || stopped()) break;
      const text = decoder.decode(result.value, { stream: !result.done });
      let records;
      try { records = tokenizer.push(text); }
      catch (failure) {
        if (!(failure instanceof SmiStreamError)) throw failure;
        if (await consume(failure.completedRecords)) { status = 'smi_limit'; error = String(failure); }
        break;
      }
      if (!await consume(records)) break;
      if (result.done) {
        if (await consume(tokenizer.finish())) complete = true;
        break;
      }
    }
    if (!stopped()) await flush();
  } catch (failure) {
    if (!stopped()) {
      status = phase;
      error = String(failure);
      // Keep complete records from earlier reads if decoding or reading fails.
      // A Worker failure is terminal: retrying that batch could duplicate work.
      if (phase === 'file_read_failure' && pending.length) {
        try { await flush(); }
        catch (flushError) { status = 'worker_failure'; error = String(flushError); }
      }
    }
  } finally {
    if (!complete) cancellation.cancel();
    cancellation.dispose();
    try { reader.releaseLock(); } catch (_) { /* no pending read or unsupported */ }
  }
  status = stopped() || status || (complete ? 'complete' : 'file_read_failure');
  return { status, observed, processed, streamComplete: complete && status === 'complete', error };
}
