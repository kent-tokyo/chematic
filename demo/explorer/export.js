// CSV export for the Local Compound Explorer. csvField/exportToCsv are pure
// and unit-testable; downloadCsv is the one non-pure (Blob/DOM) function.

export const CSV_COLUMNS = [
  'input_index', 'name', 'input_smiles', 'canonical_smiles', 'formula',
  'mw', 'logp', 'tpsa', 'hbd', 'hba', 'rotatable_bonds', 'qed',
  'lipinski_passes', 'pains_passes', 'similarity', 'parse_status', 'error', 'source_line', 'similarity_error', 'source_properties_json', 'source_stereo_diagnostics_json', 'pains_error',
];

/**
 * Format one CSV field. Guard string values that start with a tab, CR, LF,
 * or a formula marker (including after whitespace/control characters).
 * Numeric and boolean values retain their type's ordinary text representation.
 * Then RFC4180-quote commas, quotes, and line endings.
 */
export function csvField(value, columnName) {
  let s = value === null || value === undefined ? '' : String(value);
  if (typeof value === 'string' && (/^[\t\r\n]/.test(s) || /^[\s\u0000-\u001f\u007f\ufeff]*[=+\-@]/u.test(s))) {
    s = "'" + s;
  }
  if (/[",\n\r]/.test(s)) {
    s = '"' + s.replace(/"/g, '""') + '"';
  }
  return s;
}

function getColumnValue(record, columnName) {
  const d = record.descriptors;
  switch (columnName) {
    case 'input_index': return record.index;
    case 'source_line': return record.sourceLine ?? '';
    case 'name': return record.name;
    case 'input_smiles': return record.inputSmiles;
    case 'canonical_smiles': return record.canonicalSmiles ?? '';
    case 'formula': return record.formula ?? '';
    case 'mw': return d ? d.mw : '';
    case 'logp': return d ? d.logP : '';
    case 'tpsa': return d ? d.tpsa : '';
    case 'hbd': return d ? d.hbd : '';
    case 'hba': return d ? d.hba : '';
    case 'rotatable_bonds': return d ? d.rotatableBonds : '';
    case 'qed': return d ? d.qed : '';
    case 'lipinski_passes': return d ? d.lipinskiPasses : '';
    case 'pains_passes': return d?.painsPasses ?? '';
    case 'pains_error': return record.painsError ?? '';
    case 'similarity': return record.similarity ?? '';
    case 'parse_status': return record.status;
    case 'error': return record.errorMessage ?? '';
    case 'similarity_error': return record.similarityError ?? '';
    case 'source_properties_json': return record.sourceProperties == null ? '' : JSON.stringify(record.sourceProperties);
    case 'source_stereo_diagnostics_json': return record.sourceStereoDiagnostics == null ? '' : JSON.stringify(record.sourceStereoDiagnostics);
    default: return '';
  }
}

/** Serialize the given (already filtered+sorted) records as CSV text (CRLF line endings). */
export function exportToCsv(records) {
  const rows = [CSV_COLUMNS.map((c) => csvField(c, c))];
  for (const r of records) {
    rows.push(CSV_COLUMNS.map((c) => csvField(getColumnValue(r, c), c)));
  }
  return rows.map((row) => row.join(',')).join('\r\n') + '\r\n';
}

/** Trigger a browser download of `csvText` as `filename`. Not pure -- DOM/Blob only. */
export function downloadCsv(filename, csvText) {
  const blob = new Blob([csvText], { type: 'text/csv' });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  a.remove();
  URL.revokeObjectURL(url);
}
