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

/**
 * Incremental RFC4180-ish tokenizer. `push()` may end in the middle of an
 * escaped quote, CRLF, or quoted newline; completed rows are returned without
 * retaining preceding input. This lets the Explorer process large CSV files
 * through a `File.stream()` reader rather than first materializing the file.
 */
export class CsvStreamParser {
  constructor() {
    this.row = [];
    this.field = '';
    this.state = 'FIELD_START'; // FIELD_START | IN_UNQUOTED | IN_QUOTED | QUOTE_IN_QUOTED
    this.firstChunk = true;
    this.skipLfAfterCr = false;
    this.physicalLine = 1;
    this.rowStartLine = 1;
    this.previousCr = false;
  }

  _endField() {
    this.row.push(this.field);
    this.field = '';
  }

  _endRow(rows) {
    this._endField();
    Object.defineProperty(this.row, "sourceLine", { value: this.rowStartLine });
    rows.push(this.row);
    this.row = [];
    this.rowStartLine = this.physicalLine;
  }

  push(text) {
    const rows = [];
    let start = 0;
    if (this.firstChunk && text.length > 0) {
      this.firstChunk = false;
      if (text.charCodeAt(0) === 0xfeff) start = 1; // strip a UTF-8 BOM once
    }
    for (let i = start; i < text.length; i++) {
      const c = text[i];
      if (c === '\r' || (c === '\n' && !this.previousCr)) this.physicalLine++;
      this.previousCr = c === '\r';
      if (this.skipLfAfterCr) {
        this.skipLfAfterCr = false;
        if (c === '\n') continue;
      }
      if (this.state === 'QUOTE_IN_QUOTED') {
        if (c === '"') { this.field += '"'; this.state = 'IN_QUOTED'; continue; }
        if (c !== ',' && c !== '\r' && c !== '\n') {
          throw new CsvSyntaxError('Unexpected character after closing quote', this.rowStartLine, rows);
        }
        this.state = 'IN_UNQUOTED'; // reprocess the delimiter/newline below
      }
      if (this.state === 'IN_QUOTED') {
        if (c === '"') this.state = 'QUOTE_IN_QUOTED';
        else this.field += c;
        continue;
      }
      if (c === '"' && this.state === 'FIELD_START') { this.state = 'IN_QUOTED'; continue; }
      if (c === '"' && this.state === 'IN_UNQUOTED') {
        throw new CsvSyntaxError('Unexpected quote in unquoted field', this.rowStartLine, rows);
      }
      if (c === ',') { this._endField(); this.state = 'FIELD_START'; continue; }
      if (c === '\r') {
        this._endRow(rows);
        this.state = 'FIELD_START';
        this.skipLfAfterCr = true;
        continue;
      }
      if (c === '\n') { this._endRow(rows); this.state = 'FIELD_START'; continue; }
      this.field += c;
      this.state = 'IN_UNQUOTED';
    }
    return rows;
  }

  finish() {
    const rows = [];
    // A closing quote is valid at EOF; an unclosed quote cannot be parsed
    // without guessing where this record ends.
    if (this.state === 'IN_QUOTED') {
      throw new CsvSyntaxError('Unterminated quoted field', this.rowStartLine);
    }
    if (this.field !== '' || this.row.length > 0 || this.state !== 'FIELD_START') {
      this._endRow(rows);
    }
    this.state = 'FIELD_START';
    this.skipLfAfterCr = false;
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
