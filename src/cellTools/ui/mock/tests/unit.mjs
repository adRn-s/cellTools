// Unit tests of the pure functions: node --test src/cellTools/ui/mock/tests/unit.mjs
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import { decodeColumns } from '../../static/js/lib/columns.js';
import { GATES, REMOVED_BY, removedBy, numericGates, applyGates, histogram, makeTransform, extent, niceTicks, logTicks, fmt, roundTo } from '../../static/js/lib/qcmath.js';
import { describeField, phaseFields, resolvedOf } from '../../static/js/lib/fields.js';

const here = new URL('.', import.meta.url).pathname;

test('decodeColumns reads what the mock encodes (header, alignment, dtypes, categories)', () => {
  const py = `
import sys, base64
sys.path.insert(0, ${JSON.stringify(here + '../../../..')})
from cellTools.ui.mock import data
b = data.encode_columns(3, [("a", "float32", [1.5, 2.5, 3.5]), ("c", "uint16", [0, 2, 1], ["x", "y", "z"]), ("m", "uint8", [1, 0, 1])])
sys.stdout.write(base64.b64encode(b).decode())`;
  const b64 = execFileSync('python3', ['-c', py]).toString();
  const buf = Uint8Array.from(Buffer.from(b64, 'base64')).buffer;
  const d = decodeColumns(buf);
  assert.equal(d.n, 3);
  assert.deepEqual([...d.cols.a], [1.5, 2.5, 3.5]);
  assert.deepEqual([...d.cols.c], [0, 2, 1]);
  assert.deepEqual([...d.cols.m], [1, 0, 1]);
  assert.deepEqual(d.categories.c, ['x', 'y', 'z']);
  assert.ok(d.cols.a instanceof Float32Array && d.cols.c instanceof Uint16Array && d.cols.m instanceof Uint8Array);
});

const cols = () => ({
  total_counts: Float32Array.of(100, 1000, 5000, 60000, 3000),
  n_genes: Float32Array.of(50, 600, 2000, 7000, 1500),
  pct_mt: Float32Array.of(1, 2, 30, 4, 0),
  complexity: Float32Array.of(0.85, 0.9, 0.9, 0.79, 0.88),
});
const none = Object.fromEntries(GATES.map((g) => [g.field, null]));

test('applyGates: no gate keeps everything', () => {
  assert.deepEqual(applyGates(cols(), none), { kept: 5, removed: 0, failedBy: {} });
});

test('applyGates: min is >=, max_pct_mt is strict <, other max is <=, a cell can fail several gates', () => {
  const mask = new Uint8Array(5);
  const r = applyGates(cols(), { ...none, min_genes: 600, max_pct_mt: 30, max_counts: 60000, min_complexity: 0.8 }, mask);
  assert.deepEqual([...mask], [0, 1, 0, 0, 1]);   // cell0: genes 50; cell2: pct 30 not < 30; cell3: complexity .79
  assert.equal(r.kept, 2);
  assert.equal(r.removed, 3);
  assert.deepEqual(r.failedBy, { min_genes: 1, max_counts: 0, min_complexity: 1, max_pct_mt: 1 });
  const both = applyGates(cols(), { ...none, min_genes: 100, min_counts: 200 }, null);
  assert.equal(both.failedBy.min_genes, 1);
  assert.equal(both.failedBy.min_counts, 1);
  assert.equal(both.removed, 1);   // cell 0 fails both: counted once
});

test('numericGates: auto takes the resolved value of the last run, or stays off before one', () => {
  const qc = { min_genes: 'auto', max_pct_mt: 20, max_genes: null, min_counts: 'auto' };
  const g = numericGates(qc, { min_genes: 851.6 });
  assert.equal(g.min_genes, 851.6);
  assert.equal(g.max_pct_mt, 20);
  assert.equal(g.max_genes, null);
  assert.equal(g.min_counts, null);
  assert.equal(g.min_complexity, null);
});

test('applyGates on 100k cells is fast', () => {
  const n = 100000, c = { total_counts: new Float32Array(n), n_genes: new Float32Array(n), pct_mt: new Float32Array(n), complexity: new Float32Array(n) };
  for (let i = 0; i < n; i++) { c.total_counts[i] = 500 + (i % 5000); c.n_genes[i] = 200 + (i % 3000); c.pct_mt[i] = i % 40; c.complexity[i] = 0.8; }
  const mask = new Uint8Array(n), t0 = performance.now();
  for (let k = 0; k < 20; k++) applyGates(c, { ...none, min_genes: 1000, max_genes: 3000, min_counts: 600, max_counts: 5000, max_pct_mt: 20 }, mask);
  assert.ok((performance.now() - t0) / 20 < 15, 'one pass under 15 ms');
});

test('histogram: linear and log, mask, last bin includes the maximum', () => {
  const a = Float32Array.of(1, 10, 100, 1000);
  const lin = makeTransform(false), log = makeTransform(true, 0);
  assert.deepEqual([...histogram(a, lin, 0, 1000, 2, null)], [3, 1]);
  const [lo, hi] = extent(a, log);
  assert.deepEqual([lo, hi], [0, 3]);
  assert.deepEqual([...histogram(a, log, lo, hi, 3, null)], [1, 1, 2]);
  assert.deepEqual([...histogram(a, log, lo, hi, 3, Uint8Array.of(1, 0, 1, 0))], [1, 0, 1]);
  assert.ok(Math.abs(log.inv(log.fwd(250)) - 250) < 1e-9);
});

test('ticks and number formatting', () => {
  assert.deepEqual(niceTicks(0, 100, 5), [0, 20, 40, 60, 80, 100]);
  assert.deepEqual(logTicks(2, 4, 0, 10), [100, 200, 500, 1000, 2000, 5000, 10000]);
  assert.deepEqual(logTicks(2, 4, 0, 3), [100, 1000, 10000]);
  assert.equal(fmt(36125), '36.1k');
  assert.equal(fmt(851.6), '851.6');
  assert.equal(fmt(0.07), '0.07');
  assert.equal(roundTo(851.6234, 0), 852);
  assert.equal(roundTo(0.07234, 2), 0.07);
});

const schema = JSON.parse(readFileSync(here + '../fixtures/schema.json')).info.schema;
const spec = (phase, name) => phaseFields(schema, phase).find((f) => f.name === name).spec;

test('describeField covers every field of the real schema', () => {
  const kinds = {};
  for (const phase of ['qc', 'features', 'doublets', 'graph', 'umap', 'cluster']) {
    for (const { name, spec: s } of phaseFields(schema, phase)) kinds[`${phase}.${name}`] = describeField(s);
  }
  assert.deepEqual(kinds['qc.min_genes'], { kind: 'number', auto: true, nullable: false, options: [], integer: false });
  assert.equal(kinds['qc.max_genes'].nullable, true);
  assert.equal(kinds['qc.max_genes'].auto, true);
  assert.equal(kinds['qc.min_complexity'].auto, false);
  assert.equal(kinds['qc.mt_prefix'].kind, 'text');
  assert.equal(kinds['features.use_pcs'].kind, 'numenum');
  assert.deepEqual(kinds['features.use_pcs'].options, ['auto-asymptote', 'auto-elbow', 'auto-jackstraw']);
  assert.equal(kinds['features.hvg_preset'].kind, 'enum');
  assert.equal(kinds['features.hvg_preset'].nullable, true);
  assert.equal(kinds['features.n_hvg'].integer, true);
  assert.equal(kinds['doublets.enabled'].kind, 'bool');
  assert.equal(kinds['doublets.threshold'].kind, 'text');
  assert.deepEqual([kinds['doublets.sim_ratio'].kind, kinds['doublets.sim_ratio'].auto], ['number', true]);
  assert.deepEqual([kinds['graph.n_neighbors'].kind, kinds['graph.n_neighbors'].auto, kinds['graph.n_neighbors'].integer], ['number', true, true]);
  assert.equal(kinds['graph.method'].kind, 'enum');
  assert.deepEqual([kinds['cluster.resolution'].kind, kinds['cluster.resolution'].auto], ['number', true]);
  assert.equal(kinds['cluster.unweighted'].kind, 'bool');
  assert.equal(kinds['umap.engine'].kind, 'enum');
  // pending, advanced and recommend metadata come through
  assert.equal(spec('umap', 'n_neighbors').pending, false);   // real since the umap stage landed
  assert.equal(spec('qc', 'max_genes').pending, false);
  assert.equal(spec('cluster', 'quality').advanced, true);
  assert.equal(spec('cluster', 'resolution').recommend.label, 'shows stability only, not a recommendation');
});

test('resolvedOf looks in the phase of the tool that resolved the field', () => {
  const wf = { runs: { graph: { resolved: { use_pcs: 18 } }, features: { resolved: {} } } };
  assert.equal(resolvedOf(wf, 'features', 'use_pcs', { tool_phase: 'graph' }), 18);
  assert.equal(resolvedOf(wf, 'features', 'n_hvg', {}), undefined);
});

test('removedBy: same rule and codes as the server (strict max_pct_mt, several, off gates, NaN)', () => {
  const c = {
    total_counts: Float32Array.of(100, 100, 100, 100, NaN),
    n_genes: Float32Array.of(50, 50, 50, 5, 50),
    pct_mt: Float32Array.of(1, 20, 5, 30, 1),
    complexity: Float32Array.of(.5, .5, .5, .5, .5),
  };
  const off = Object.fromEntries(GATES.map((g) => [g.field, null]));
  const out = removedBy(c, { ...off, min_genes: 10, max_pct_mt: 20, max_counts: 1000 });
  assert.deepEqual([...out].map((i) => REMOVED_BY[i]), ['pass', 'max_pct_mt', 'pass', 'several', 'max_counts']);
  assert.deepEqual([...removedBy(c, off)], [0, 0, 0, 0, 0]);   // every gate off
  assert.equal(REMOVED_BY.length, 9);
});
