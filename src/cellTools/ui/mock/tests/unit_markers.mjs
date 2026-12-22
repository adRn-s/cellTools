// Unit tests of the Markers screen's pure helpers (static/js/lib/markers.js). Run: node --test <this file>
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as M from '../../static/js/lib/markers.js';

test('fmtP: p = 0 is the floor, null is a dash, small values in exponent form', () => {
  assert.equal(M.fmtP(0), '<1e-300');
  assert.equal(M.fmtP(null), '–');
  assert.equal(M.fmtP(3.2e-7), '3.20e-7');
  assert.equal(M.fmtP(0.2), '0.200');
});

test('pAdjHeader names the method', () => {
  assert.equal(M.pAdjHeader('bh'), 'p_adj (BH)');
  assert.equal(M.pAdjHeader('holm'), 'p_adj (Holm)');
});

test('effectiveContrasts: the empty preset expands to every cluster vs rest', () => {
  assert.deepEqual(M.effectiveContrasts([], ['0', '1']), [{ a: ['0'], b: 'rest' }, { a: ['1'], b: 'rest' }]);
  const explicit = [{ a: ['0', '1'], b: ['2'] }];
  assert.equal(M.effectiveContrasts(explicit, ['0', '1', '2']), explicit);
});

test('contrastStatus: stale cluster is reported as missing, not dropped', () => {
  const st = M.contrastStatus({ a: ['7'], b: 'rest' }, ['0', '1']);
  assert.deepEqual(st.missing, ['7']);
  assert.equal(st.ok, false);
});

test('contrastStatus: a cluster in both sides and empty sides are errors', () => {
  assert.match(M.contrastStatus({ a: ['0', '1'], b: ['1'] }, ['0', '1']).error, /both sides/);
  assert.match(M.contrastStatus({ a: [], b: 'rest' }, ['0']).error, /side a is empty/);
  assert.match(M.contrastStatus({ a: ['0'], b: [] }, ['0']).error, /side b is empty/);
  assert.equal(M.contrastStatus({ a: ['0'], b: 'rest' }, ['0', '1']).ok, true);
});

test('toggleMember: adding to a side removes the cluster from the other side', () => {
  const c = { a: ['0'], b: ['1'] };
  assert.deepEqual(M.toggleMember(c, 'b', '0'), { a: [], b: ['1', '0'] });
  assert.deepEqual(M.toggleMember(c, 'a', '1'), { a: ['0', '1'], b: [] });
  assert.deepEqual(M.toggleMember(c, 'a', '0'), { a: [], b: ['1'] });
});

test('toggleMember: side b at rest is not a list and is left alone', () => {
  assert.deepEqual(M.toggleMember({ a: ['0'], b: 'rest' }, 'a', '2'), { a: ['0', '2'], b: 'rest' });
});

test('setBRest: switching off rest starts an empty list', () => {
  assert.deepEqual(M.setBRest({ a: ['0'], b: 'rest' }, false), { a: ['0'], b: [] });
  assert.deepEqual(M.setBRest({ a: ['0'], b: ['1'] }, true), { a: ['0'], b: 'rest' });
});

test('tableQuery: defaults are omitted, filters and sort are passed through', () => {
  assert.equal(M.tableQuery({ contrast: '0 vs rest', limit: 100, direction: 'both' }), 'contrast=0+vs+rest');
  const q = M.tableQuery({
    contrast: '1 vs rest', offset: 200, limit: 50, sort: 'p_adj', order: 'desc', q: ' Cd3 ',
    direction: 'up', minAbsLog2fc: 0.5, maxPAdj: 0.05, minPct: 0.1, testedOnly: true,
  });
  const p = new URLSearchParams(q);
  assert.equal(p.get('offset'), '200');
  assert.equal(p.get('limit'), '50');
  assert.equal(p.get('sort'), 'p_adj');
  assert.equal(p.get('order'), 'desc');
  assert.equal(p.get('q'), 'Cd3');
  assert.equal(p.get('direction'), 'up');
  assert.equal(p.get('min_abs_log2fc'), '0.5');
  assert.equal(p.get('max_p_adj'), '0.05');
  assert.equal(p.get('min_pct'), '0.1');
  assert.equal(p.get('tested'), 'true');
});

test('tableQuery: max_p_adj of 1 and an empty search are no filter', () => {
  const p = new URLSearchParams(M.tableQuery({ maxPAdj: 1, q: '  ' }));
  assert.equal(p.has('max_p_adj'), false);
  assert.equal(p.has('q'), false);
});

test('nextSort: a new column starts ascending, the same column flips', () => {
  assert.deepEqual(M.nextSort({ sort: null, order: 'asc' }, 'z'), { sort: 'z', order: 'asc' });
  assert.deepEqual(M.nextSort({ sort: 'z', order: 'asc' }, 'z'), { sort: 'z', order: 'desc' });
  assert.deepEqual(M.nextSort({ sort: 'z', order: 'desc' }, 'p'), { sort: 'p', order: 'asc' });
});

test('contrastLabel: a+b vs rest, a+b vs c in col=ids; empty side reads as an ellipsis', () => {
  assert.equal(M.contrastLabel({ a: ['0'], b: 'rest' }), '0 vs rest');
  assert.equal(M.contrastLabel({ a: ['0', '2'], b: ['3'] }), '0+2 vs 3');
  const within = { column: 'condition', ids: ['ctrl', 'treated'] };
  assert.equal(M.contrastLabel({ a: ['0'], b: ['3'], within }), '0 vs 3 in condition=ctrl+treated');
  assert.equal(M.contrastLabel({ a: [], b: ['3'] }), '… vs 3');
});

test('contrastStatus: missing ids are reported, not dropped; overlap and empty sides are errors', () => {
  const have = ['0', '1', '2'];
  assert.deepEqual(M.contrastStatus({ a: ['0', '9'], b: 'rest' }, have).missing, ['9']);
  assert.equal(M.contrastStatus({ a: ['0'], b: 'rest' }, have).ok, true);
  assert.match(M.contrastStatus({ a: ['0', '1'], b: ['1'] }, have).error, /cluster 1 is in both sides/);
  assert.match(M.contrastStatus({ a: ['0'], b: [] }, have).error, /side b is empty/);
  const empty = { a: ['0'], b: ['2'], within: { column: 'sample', ids: [] } };
  assert.match(M.contrastStatus(empty, have).error, /pick at least one id/);
});

test('setWithinColumn: null drops the key; a column starts with no ids; toggleWithinId flips membership', () => {
  const w = M.setWithinColumn({ a: ['0'], b: 'rest' }, 'sample');
  assert.deepEqual(w.within, { column: 'sample', ids: [] });
  assert.equal('within' in M.setWithinColumn(w, null), false);
  const on = M.toggleWithinId(w, 'S1');
  assert.deepEqual(on.within.ids, ['S1']);
  assert.deepEqual(M.toggleWithinId(on, 'S1').within.ids, []);
});

test('splitWarnings: small-side notices are grouped apart from the other warnings', () => {
  const small = 'contrast "0 vs rest": side a has 12 cells (fewer than 300); the test is weak';
  const share = 'contrast "5 vs rest": side b holds 93 % of the cells of the contrast; the other side is too small to give a sharp test';
  const { small: s, other } = M.splitWarnings([small, 'mock note', share]);
  assert.equal(s.length, 2);
  assert.deepEqual(other, ['mock note']);
  assert.deepEqual(M.splitWarnings(null), { small: [], other: [] });
});

test('volcanoDomain: symmetric, covers the threshold and the largest -log10 p_adj', () => {
  const d = M.volcanoDomain([-1, 0.5, 3], [1, 300, 0], 0.25);
  assert.equal(d.x0, -3 * 1.05);
  assert.equal(d.x1, 3 * 1.05);
  assert.equal(d.y1, 300 * 1.05);
  const e = M.volcanoDomain([0.1], [0], 0.25);
  assert.equal(e.x1, 0.25 * 1.05);
  assert.ok(e.y1 >= M.SIG_LINE);
});

test('volcanoLines: both sides, or the positive side only with only_pos', () => {
  assert.deepEqual(M.volcanoLines(0.25, false).x, [-0.25, 0.25]);
  assert.deepEqual(M.volcanoLines(0.25, true).x, [0.25]);
  assert.ok(Math.abs(M.volcanoLines(0.25, false).y - 1.30103) < 1e-4);
});

test('nearestIndex: nearest point within the radius, else -1', () => {
  const px = [10, 50, 52], py = [10, 40, 41];
  assert.equal(M.nearestIndex(px, py, 51, 42, 6), 2);
  assert.equal(M.nearestIndex(px, py, 100, 100, 6), -1);
  assert.equal(M.nearestIndex([], [], 0, 0, 6), -1);
});

test('clampTop: integers 1 to 20, default 5 for junk', () => {
  assert.equal(M.clampTop(0), 1);
  assert.equal(M.clampTop(25), 20);
  assert.equal(M.clampTop('7'), 7);
  assert.equal(M.clampTop(2.6), 3);
  assert.equal(M.clampTop('x'), 5);
});

test('dotRadius: area proportional to the detected fraction', () => {
  assert.equal(M.dotRadius(0, 8), 0);
  assert.equal(M.dotRadius(1, 8), 8);
  assert.ok(Math.abs(M.dotRadius(0.25, 8) - 4) < 1e-12);
});

test('dotColourT: each group mean over the gene maximum; all zero stays zero', () => {
  assert.deepEqual(M.dotColourT([1, 2, 4]), [0.25, 0.5, 1]);
  assert.deepEqual(M.dotColourT([0, 0]), [0, 0]);
});

test('dotFill: light at 0, dark at 1, clamped outside', () => {
  assert.equal(M.dotFill(0), 'rgb(236, 241, 246)');
  assert.equal(M.dotFill(1), 'rgb(0, 84, 147)');
  assert.equal(M.dotFill(2), M.dotFill(1));
});

test('estimateRuntime: wilcoxon has no model; mast and pseudobulk grow with their inputs', () => {
  assert.equal(M.estimateRuntime('wilcoxon', { genes: 1e4, cellsA: 1e3, cellsB: 1e3, profiles: 20, threads: 4 }), 0);
  const base = { genes: 1e4, cellsA: 1e3, cellsB: 1e3, profiles: 20, threads: 4 };
  assert.ok(M.estimateRuntime('mast', { ...base, cellsA: 2e3 }) > M.estimateRuntime('mast', base));
  assert.ok(M.estimateRuntime('mast', { ...base, threads: 1 }) > M.estimateRuntime('mast', { ...base, threads: 8 }));
  assert.ok(M.estimateRuntime('pseudobulk', { ...base, profiles: 40 }) > M.estimateRuntime('pseudobulk', base));
  assert.equal(M.estimateRuntime('pseudobulk', { profiles: 0 }), M.RUNTIME_MODEL.pseudobulk.fixed);
});

test('unavailableTests: null marks a missing engine; absent or failed engines count as all available', () => {
  assert.deepEqual(M.unavailableTests({ rscript: '/x', r: '4.5', mast: null, edger: '4.10' }), {
    mast: 'mast needs R with MAST; not available in this image',
  });
  assert.deepEqual(M.unavailableTests(null), {});
  assert.deepEqual(M.unavailableTests(undefined), {});
});

test('sendable: pseudobulk-only keys leave the request for the other tests', () => {
  const v = { test: 'wilcoxon', sample: 'batch', min_cells: 10, design: 'auto', p_adjust: 'bh' };
  assert.deepEqual(M.sendable(v, 'mast'), { test: 'wilcoxon', p_adjust: 'bh' });
  assert.deepEqual(M.sendable(v, 'pseudobulk'), v);
});

test('pCaveat: each test has its own note; an unknown test falls back to the wilcoxon note', () => {
  assert.notEqual(M.pCaveat('pseudobulk'), M.pCaveat('wilcoxon'));
  assert.notEqual(M.pCaveat('mast'), M.pCaveat('wilcoxon'));
  assert.equal(M.pCaveat('nope'), M.pCaveat('wilcoxon'));
});

test('fmtEstimate: seconds, minutes, hours', () => {
  assert.equal(M.fmtEstimate(5), '~ 5 s');
  assert.equal(M.fmtEstimate(240), '~ 4 min');
  assert.equal(M.fmtEstimate(7200), '~ 2.0 h');
});

test('contrastCells: side a from its ids, rest = everything else, summed over contrasts', () => {
  const groups = [{ id: '0', n: 100 }, { id: '1', n: 50 }, { id: '2', n: 25 }];
  const list = [{ a: ['0'], b: 'rest' }, { a: ['1'], b: ['2'] }];
  assert.deepEqual(M.contrastCells(list, groups), { cellsA: 150, cellsB: 75 + 25 });
});
