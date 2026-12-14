// Unit tests: suggested QC thresholds (must equal what the tool resolves) and the auto-rules / reset logic.
//   node --test src/cellTools/ui/mock/tests/unit_rules.mjs
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { madBound, median, suggestedGates, mitoSummary } from '../../static/js/lib/qcmath.js';
import { computeChanges, describeChanges, autoRulesOf, sweepCount } from '../../static/js/lib/apply.js';
import { phaseFields } from '../../static/js/lib/fields.js';

const here = new URL('.', import.meta.url).pathname;

function martzloff() {
  const lines = gunzipSync(readFileSync(here + '../fixtures/qc_cells.tsv.gz')).toString().trim().split('\n').slice(1);
  const c = { total_counts: [], n_genes: [], pct_mt: [], complexity: [] };
  for (const l of lines) { const v = l.split('\t').map(Number); c.total_counts.push(v[0]); c.n_genes.push(v[1]); c.pct_mt.push(v[2]); c.complexity.push(v[3]); }
  return c;
}

test('suggested thresholds equal what cellQC-rna resolves on the martzloff cells (all 7022, not only the passing ones)', () => {
  const c = martzloff();
  assert.equal(c.n_genes.length, 7022);
  const s = suggestedGates({ total_counts: Float32Array.from(c.total_counts), n_genes: Float32Array.from(c.n_genes) });
  // cellQC-rna --mt-prefix mt- --min-genes auto --max-genes auto --min-counts auto --max-counts auto
  assert.ok(Math.abs(s.min_genes - 851.5881982330974) < 1e-6, 'min_genes ' + s.min_genes);
  assert.ok(Math.abs(s.max_genes - 7964.4) < 0.06, 'max_genes ' + s.max_genes);
  assert.ok(Math.abs(s.min_counts - 1263.7) < 0.06, 'min_counts ' + s.min_counts);
  assert.ok(Math.abs(s.max_counts - 46764.6) < 0.06, 'max_counts ' + s.max_counts);
});

test('madBound follows rust/src/metrics.rs: median of finite values, zero MAD gives the median, floor at 0', () => {
  const xs = Array.from({ length: 19 }, (_, i) => Math.expm1(i + 21));   // log1p values 21..39: median 30, MAD 5
  assert.ok(Math.abs(Math.log1p(madBound(xs, false)) - (30 - 3 * 1.4826 * 5)) < 1e-9);
  assert.ok(Math.abs(Math.log1p(madBound(xs, true)) - (30 + 3 * 1.4826 * 5)) < 1e-9);
  const low = Array.from({ length: 19 }, (_, i) => Math.expm1(i + 1));   // lower bound below 0 in log space: floored at 0
  assert.equal(madBound(low, false), 0);
  assert.ok(Math.abs(madBound(new Array(10).fill(7), false) - 7) < 1e-9);   // expm1(log1p(7))
  assert.ok(Math.abs(madBound(new Array(10).fill(7), true) - 7) < 1e-9);
  assert.equal(madBound([0, 0, 0, 0, 100], false), 0);           // median 0, MAD 0
  assert.equal(median([4, 1, 3, 2]), 2.5);
  assert.equal(median([3, NaN, 1, 2]), 2);
  assert.ok(Number.isNaN(madBound([], true)));
  assert.ok(madBound([1, 2, 3, 4, 1000], false) >= 0);
});

test('mitoSummary: percentiles and the nuclei hint', () => {
  const nuclei = new Float32Array(1000).fill(0).map((_, i) => (i > 980 ? 3 : 0.01));
  const s = mitoSummary(nuclei);
  assert.equal(s.nucleiLike, true);
  assert.ok(s.p95 < 1 && s.p99 >= 3);
  assert.equal(mitoSummary(Float32Array.from({ length: 100 }, (_, i) => i / 10)).nucleiLike, false);
});

const schema = JSON.parse(readFileSync(here + '../fixtures/schema.json')).info.schema;
const fields = (phase) => phaseFields(schema, phase);
const defaults = (phase) => Object.fromEntries(fields(phase).map((f) => [f.name, f.spec.default]));

test('computeChanges auto: only the opt-in fields that carry recommend.apply, features sets both together', () => {
  const qc = computeChanges(fields('qc'), defaults('qc'), 'auto');
  assert.deepEqual(qc.map((c) => [c.name, c.from, c.to]), [['min_genes', 200, 'auto']]);
  const feat = computeChanges(fields('features'), defaults('features'), 'auto');
  assert.deepEqual(feat.map((c) => [c.name, c.to]).sort(), [['select_pcs', 'asymptote'], ['use_pcs', 'auto-asymptote']]);
  assert.deepEqual(computeChanges(fields('graph'), defaults('graph'), 'auto').map((c) => [c.name, c.to]), [['n_neighbors', 'auto']]);
  // diagnostic or rule-less fields are not touched: cluster.resolution, doublets, umap
  for (const p of ['cluster', 'doublets', 'umap']) assert.deepEqual(computeChanges(fields(p), defaults(p), 'auto'), [], p);
  assert.deepEqual(autoRulesOf(fields('features')).map((r) => r.name), ['select_pcs', 'use_pcs']);
});

test('computeChanges is idempotent and reports what changed', () => {
  const cur = { ...defaults('qc'), min_genes: 'auto' };
  assert.deepEqual(computeChanges(fields('qc'), cur, 'auto'), []);
  const ch = computeChanges(fields('qc'), defaults('qc'), 'auto');
  assert.equal(describeChanges(ch), 'changed: min_genes 200 -> auto');
  assert.equal(describeChanges([]), 'nothing to change');
  assert.equal(describeChanges(computeChanges(fields('features'), defaults('features'), 'auto')).startsWith('changed: select_pcs none -> asymptote'), true);
});

test('computeChanges defaults: every field back to the schema default, nothing for a default form', () => {
  assert.deepEqual(computeChanges(fields('qc'), defaults('qc'), 'defaults'), []);
  const edited = { ...defaults('qc'), min_genes: 'auto', max_pct_mt: 5, max_genes: 8000, mt_prefix: 'mt-' };
  const ch = computeChanges(fields('qc'), edited, 'defaults');
  assert.deepEqual(ch.map((c) => [c.name, c.to]).sort(), [['max_genes', null], ['max_pct_mt', 20], ['min_genes', 200], ['mt_prefix', 'MT-']]);
  const cl = computeChanges(fields('cluster'), { ...defaults('cluster'), resolution: 'auto' }, 'defaults');
  assert.deepEqual(cl.map((c) => [c.name, c.to]), [['resolution', 1]]);
});

test('sweepCount', () => {
  assert.equal(sweepCount(0.2, 2.0, 0.2), 10);
  assert.equal(sweepCount(0.1, 0.5, 0.1), 5);
  assert.equal(sweepCount(1, 1, 0.1), 1);
  assert.equal(sweepCount(2, 1, 0.1), 0);
  assert.equal(sweepCount(0.2, 2, 0), 0);
});
