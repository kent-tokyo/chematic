import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import test from 'node:test';
import { readFileSync } from 'node:fs';
const require = createRequire(import.meta.url);
const w = require(process.env.CHEMATIC_WASM_MODULE || '../pkg-node/chematic_wasm.js');

test('opt-in regulatory bindings select real effective-date editions', { skip: !w.regulatory_screen_json }, () => {
  const r = JSON.parse(w.regulatory_screen_json('{"cas":"108-10-1"}', 'jp_ishl', '2027-04-01'));
  assert.equal(r.status, 'needs_review');
  assert.equal(r.matches[0].entry.codes.label_threshold_percent_raw, '0.1');
  const legacy = JSON.parse(w.regulatory_lookup_json('{"cas":"71-43-2"}', 'JP', '2026-12-27'));
  assert.equal(legacy.matches[0].cas, '71-43-2');
  assert.throws(() => w.regulatory_screen_json('{"cas":"bad"}', 'jp_ishl', '2026-12-27'));
});

test('opt-in GHS bindings require explicit local data and retain qualifiers', { skip: !w.ghs_lookup_json }, () => {
  const data = readFileSync(new URL('../../chematic-ghs/tests/fixtures/synthetic-catalog.json', import.meta.url), 'utf8');
  assert.throws(() => w.ghs_lookup_json('{"cas":"71-43-2"}', 'JP', '2026-12-27'));
  const r = JSON.parse(w.ghs_lookup_json('{"name":"Synthetic QA material"}', 'TEST', '2026-12-27', data));
  assert.equal(r.state, 'found');
  const published = r.matches.find(m => m.record.classifications[0].label_elements_reported);
  const liquid = published.record.classifications[0];
  assert.ok(liquid.hazard_statements.some(s => s.code === 'H225'));
  assert.ok(liquid.pictograms.includes('GHS02'));
  assert.deepEqual(liquid.signal_words, ['危険', '警告']);
  const reusable = new w.GhsCatalog(data);
  assert.equal(JSON.parse(reusable.lookup('{"name":"Synthetic QA material"}', 'TEST', '2026-12-27')).state, 'found');
  reusable.free();
  const stale = JSON.parse(w.ghs_lookup_json('{"name":"Synthetic QA material"}', 'TEST', '2026-12-28', data));
  assert.equal(stale.state, 'outside_source_period');
});

test('structured SDS roundtrip and consistency checks do not author missing safety advice', { skip: !w.sds_validate_json }, () => {
  const text = readFileSync(new URL('../../chematic-sds/tests/fixtures/synthetic-sds.json', import.meta.url), 'utf8');
  assert.deepEqual(JSON.parse(w.sds_roundtrip_json(text)), JSON.parse(text));
  assert.equal(JSON.parse(w.sds_validate_json(text)).consistent, true);
  assert.equal(JSON.parse(w.sds_validate_json(text)).status, 'needs_review');
  assert.deepEqual(JSON.parse(w.sds_compare_json(text, text)).changes, []);
  const written = JSON.parse(w.sds_to_mhlw_json(text));
  assert.equal(written.mhlw.Datasheet.IssueDate, '2026-12-27');
  const read = JSON.parse(w.sds_from_mhlw_json(JSON.stringify(written.mhlw)));
  assert.equal(read.document.sections.length, 16);
  assert.throws(() => w.sds_roundtrip_json(text.replace('"min": 100', '"min": 0.099999999999999999999')));
  const draft = JSON.parse(text);
  draft.sections[0].text = '';
  const report = JSON.parse(w.sds_validate_json(JSON.stringify(draft)));
  assert.equal(report.consistent, false);
  assert.ok(report.issues.some(i => i.code === 'required'));
  assert.throws(() => w.sds_validate_json('{"schema_version":99}'));
});

test('mixture rules retain exact decimal boundaries and unknown exclusions', { skip: !w.mixture_evaluate_json }, () => {
  const base = '../../chematic-regulatory/tests/fixtures/';
  const rules = JSON.parse(readFileSync(new URL(base + 'synthetic-rules.json', import.meta.url), 'utf8'));
  const mixture = JSON.parse(readFileSync(new URL(base + 'synthetic-mixture.json', import.meta.url), 'utf8'));
  const assess = () => JSON.parse(w.mixture_evaluate_json(JSON.stringify(mixture), '2026-12-27', JSON.stringify(rules))).assessments[0];
  assert.equal(assess().status, 'applicable');
  assert.equal(assess().total.min, '0.3');
  rules.rules[0].threshold.inclusive = false;
  assert.equal(assess().status, 'not_applicable');
  mixture.facts = [];
  rules.rules[0].threshold.inclusive = true;
  assert.equal(assess().status, 'insufficient_information');
  assert.equal(JSON.parse(w.mixture_evaluate_json(JSON.stringify(mixture), '2026-12-27')).assessments.length, 649);
});

test('foreign source identifiers remain distinct from CAS in a local registry', { skip: !w.regulatory_code_lookup_json }, () => {
  const data = readFileSync(new URL('../../chematic-regulatory/tests/fixtures/synthetic-international.json', import.meta.url), 'utf8');
  const r = JSON.parse(w.regulatory_code_lookup_json('accession_number', 'QA-ACCESSION', 'us_tsca', '2026-12-27', data));
  assert.equal(r.status, 'needs_review');
  assert.deepEqual(r.matches[0].entry.cas_numbers, []);
  assert.equal(r.matches[0].entry.codes.ACTIVITY, 'INACTIVE');
  const reusable = new w.RegulatoryRegistry(data);
  assert.equal(JSON.parse(reusable.screen_code('accession_number', 'QA-ACCESSION', 'us_tsca', '2026-12-27')).status, 'needs_review');
  assert.equal(JSON.parse(reusable.screen('{"name":"Original synthetic QA only"}', 'us_tsca', '2026-12-27')).matches.length, 1);
  reusable.free();
  assert.throws(() => w.regulatory_code_lookup_json('CAS', 'QA-ACCESSION', 'us_tsca', '2026-12-27', data));
});
