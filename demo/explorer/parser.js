// Pure input-parsing functions for the Local Compound Explorer.
// No DOM access, no WASM calls -- everything here is unit-testable in plain Node.

const SMILES_COLUMN_CANDIDATES = ['smiles', 'SMILES', 'canonical_smiles', 'structure'];
const NAME_COLUMN_CANDIDATES = ['name', 'Name', 'compound', 'id', 'ID'];

/** A malformed CSV record and its one-based starting line. */
export class CsvSyntaxError extends Error {
  constructor(message, line, completedRows = []) {
    super(`${message} (record starts at line ${line})`);
    this.name = 'CsvSyntaxError';
    this.line = line;
    this.completedRows = completedRows;
  }
}

/** Resource-limit failure; completed rows and source line are retained. */
export class CsvLimitError extends CsvSyntaxError {
  constructor(resource, limit, line, completedRows = []) {
    super(`CSV ${resource} limit exceeded (${limit})`, line, completedRows);
    this.name = 'CsvLimitError';
    this.resource = resource;
    this.limit = limit;
  }
}

// Counts use UTF-16 code units, matching JavaScript string lengths, not bytes.
export const CSV_STREAM_LIMITS = Object.freeze({
  maxFieldChars: 4 * 1024 * 1024,
  maxRecordChars: 16 * 1024 * 1024,
  maxColumns: 16384,
  maxRecords: 200001,
  maxTotalChars: 256 * 1024 * 1024,
  maxRecordLines: 100000,
});

/**
 * Incremental RFC4180-ish tokenizer. `push()` may end in the middle of an
 * escaped quote, CRLF, or quoted newline; completed rows are returned without
 * retaining preceding input. This lets the Explorer process large CSV files
 * through a `File.stream()` reader rather than first materializing the file.
 */
export class CsvStreamParser {
  constructor(limits = {}) {
    if (!limits || typeof limits !== 'object' || Array.isArray(limits)) throw new TypeError('Invalid CSV limits');
    for (const key of Object.keys(limits)) {
      if (!Object.prototype.hasOwnProperty.call(CSV_STREAM_LIMITS, key)) throw new TypeError(`Unknown CSV limit: ${key}`);
    }
    this.limits = { ...CSV_STREAM_LIMITS, ...limits };
    for (const [key, value] of Object.entries(this.limits)) {
      if (!Number.isSafeInteger(value) || value < 1) throw new RangeError(`Invalid CSV limit: ${key}`);
    }
    this.failed = false;
    this.finished = false;
    this.totalChars = 0;
    this.recordChars = 0;
    this.records = 0;
    this.row = [];
    this.field = '';
    this.state = 'FIELD_START'; // FIELD_START | IN_UNQUOTED | IN_QUOTED | QUOTE_IN_QUOTED
    this.firstChunk = true;
    this.skipLfAfterCr = false;
    this.physicalLine = 1;
    this.rowStartLine = 1;
    this.previousCr = false;
  }

  _limit(resource, limit, rows) {
    this.failed = true;
    throw new CsvLimitError(resource, limit, this.rowStartLine, rows);
  }

  _append(value, rows) {
    if (this.field.length + value.length > this.limits.maxFieldChars) {
      this._limit('field characters', this.limits.maxFieldChars, rows);
    }
    this.field += value;
  }

  _endField(rows) {
    if (this.row.length >= this.limits.maxColumns) this._limit('columns', this.limits.maxColumns, rows);
    this.row.push(this.field);
    this.field = '';
  }

  _endRow(rows) {
    if (this.records >= this.limits.maxRecords) this._limit('records', this.limits.maxRecords, rows);
    this._endField(rows);
    this.records++;
    this.recordChars = 0;
    Object.defineProperty(this.row, "sourceLine", { value: this.rowStartLine });
    rows.push(this.row);
    this.row = [];
    this.rowStartLine = this.physicalLine;
  }

  push(text) {
    if (this.failed || this.finished) throw new Error('CSV parser is closed');
    if (typeof text !== 'string') throw new TypeError('CSV chunk must be a string');
    const rows = [];
    let start = 0;
    if (this.firstChunk && text.length > 0) {
      this.firstChunk = false;
      if (text.charCodeAt(0) === 0xfeff) start = 1; // strip a UTF-8 BOM once
    }
    for (let i = start; i < text.length; i++) {
      const c = text[i];
      this.totalChars++;
      if (this.totalChars > this.limits.maxTotalChars) this._limit('total characters', this.limits.maxTotalChars, rows);
      if (c === '\r' || (c === '\n' && !this.previousCr)) this.physicalLine++;
      this.previousCr = c === '\r';
      if (this.skipLfAfterCr) {
        this.skipLfAfterCr = false;
        if (c === '\n') continue;
      }
      const rowTerminator = (c === '\r' || c === '\n') && this.state !== 'IN_QUOTED';
      if (!rowTerminator && ++this.recordChars > this.limits.maxRecordChars) {
        this._limit('record characters', this.limits.maxRecordChars, rows);
      }
      if (this.state === 'IN_QUOTED' && this.physicalLine - this.rowStartLine + 1 > this.limits.maxRecordLines) {
        this._limit('record lines', this.limits.maxRecordLines, rows);
      }
      if (this.state === 'QUOTE_IN_QUOTED') {
        if (c === '"') { this._append('"', rows); this.state = 'IN_QUOTED'; continue; }
        if (c !== ',' && c !== '\r' && c !== '\n') {
          this.failed = true;
          throw new CsvSyntaxError('Unexpected character after closing quote', this.rowStartLine, rows);
        }
        this.state = 'IN_UNQUOTED'; // reprocess the delimiter/newline below
      }
      if (this.state === 'IN_QUOTED') {
        if (c === '"') this.state = 'QUOTE_IN_QUOTED';
        else this._append(c, rows);
        continue;
      }
      if (c === '"' && this.state === 'FIELD_START') { this.state = 'IN_QUOTED'; continue; }
      if (c === '"' && this.state === 'IN_UNQUOTED') {
        this.failed = true;
        throw new CsvSyntaxError('Unexpected quote in unquoted field', this.rowStartLine, rows);
      }
      if (c === ',') { this._endField(rows); this.state = 'FIELD_START'; continue; }
      if (c === '\r') {
        this._endRow(rows);
        this.state = 'FIELD_START';
        this.skipLfAfterCr = true;
        continue;
      }
      if (c === '\n') { this._endRow(rows); this.state = 'FIELD_START'; continue; }
      this._append(c, rows);
      this.state = 'IN_UNQUOTED';
    }
    return rows;
  }

  finish() {
    if (this.failed || this.finished) throw new Error('CSV parser is closed');
    const rows = [];
    // A closing quote is valid at EOF; an unclosed quote cannot be parsed
    // without guessing where this record ends.
    if (this.state === 'IN_QUOTED') {
      this.failed = true;
      throw new CsvSyntaxError('Unterminated quoted field', this.rowStartLine);
    }
    if (this.field !== '' || this.row.length > 0 || this.state !== 'FIELD_START') {
      this._endRow(rows);
    }
    this.state = 'FIELD_START';
    this.skipLfAfterCr = false;
    this.finished = true;
    return rows;
  }
}

/** Parse a complete CSV string through the same incremental tokenizer. */
export function parseCsvText(text) {
  const parser = new CsvStreamParser();
  return [...parser.push(text), ...parser.finish()];
}

/**
 * Case-insensitive exact-match column detection against the fixed
 * candidate lists. Returns {smilesCol, nameCol}, each a 0-based index or
 * null if no header cell matched.
 */
export function detectColumns(headerRow) {
  const lower = headerRow.map((h) => h.trim().toLowerCase());
  const findCol = (candidates) => {
    for (const cand of candidates) {
      const idx = lower.indexOf(cand.toLowerCase());
      if (idx !== -1) return idx;
    }
    return null;
  };
  // Multiple recognized structure columns are ambiguous; let the user choose
  // instead of silently selecting one of possibly different representations.
  const smilesCandidates = new Set(SMILES_COLUMN_CANDIDATES.map((c) => c.toLowerCase()));
  const smilesMatches = lower.map((value, index) => smilesCandidates.has(value) ? index : -1).filter((index) => index !== -1);
  return {
    smilesCol: smilesMatches.length === 1 ? smilesMatches[0] : null,
    nameCol: findCol(NAME_COLUMN_CANDIDATES),
  };
}

/** Convert a CSV data row to an analyzable record, or null if fully blank. */
export function csvRowToRawRecord(row, smilesCol, nameCol) {
  if (row.length === 0 || row.every((cell) => cell.trim() === '')) return null;
  const smiles = (row[smilesCol] ?? '').trim();
  const name = nameCol !== null ? (row[nameCol] ?? '').trim() : '';
  const record = { name, smiles };
  if (row.sourceLine !== undefined) record.sourceLine = row.sourceLine;
  if (!smiles) record.sourceError = 'Missing SMILES in CSV row.';
  return record;
}

/** Convert data rows, retaining nonblank rows without SMILES as errors. */
export function csvRowsToRawRecords(rows, smilesCol, nameCol) {
  return rows.slice(1).map((row) => csvRowToRawRecord(row, smilesCol, nameCol)).filter(Boolean);
}

/** Retain a recognized name column after a manual SMILES column choice. */
export function csvRowsFromColumnChoice(rows, smilesCol) {
  const { nameCol } = detectColumns(rows[0]);
  return csvRowsToRawRecords(rows, smilesCol, nameCol === smilesCol ? null : nameCol);
}

/**
 * Parse `.smi`/newline-SMILES text: one record per non-blank, non-comment line, SMILES
 * first, an optional whitespace-separated name as the remainder of the
 * line (matches chematic-smiles' own smi_file convention).
 */
export function parseSmiFileText(text) {
  const records = [];
  for (const [index, rawLine] of text.split(/\r\n|\r|\n/).entries()) {
    const line = rawLine.trim();
    if (!line || line.startsWith("#")) continue;
    const match = line.match(/^(\S+)\s*(.*)$/);
    if (!match) continue;
    records.push({ smiles: match[1], name: match[2].trim(), sourceLine: index + 1 });
  }
  return records;
}

export { SMILES_COLUMN_CANDIDATES, NAME_COLUMN_CANDIDATES };

/** Incrementally decode UTF-8 CSV bytes, rejecting malformed sequences. */
export function createCsvDecoder() {
  const decoder = new TextDecoder("utf-8", { fatal: true });
  return (bytes, done = false) => decoder.decode(bytes, { stream: !done });
}

/** Keep SDF record positions and a parser error for rejected records. */
export function sdfEntryToRawRecord(entry) {
  const index = entry.input_index;
  if (entry.status === 'accepted' && entry.record) {
    return { index, name: entry.record.name, smiles: entry.record.smiles, sourceProperties: entry.record.properties ?? null, sourceStereoDiagnostics: entry.record.stereo_diagnostics ?? null };
  }
  const reason = typeof entry.error === 'string' && entry.error.trim()
    ? entry.error : 'SDF record was rejected before descriptor analysis.';
  return { index, name: `SDF record ${index + 1}`, smiles: '', sourceError: reason };
}
