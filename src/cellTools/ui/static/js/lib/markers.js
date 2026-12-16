// Pure helpers of the Markers screen: contrast form logic, table query, p-value text, plot scaling.
// No DOM here: the unit tests (mock/tests/unit_markers.mjs) import this file under node.

export const TOP_DEFAULT = 5;
export const TOP_MAX = 20;
export const LOG10_P_CAP = 300;          // neglog10_p_adj is capped here by the tool (p_adj = 0 maps to it)
export const SIG_LINE = -Math.log10(0.05);

// ---- p-values and numbers -------------------------------------------------------------------

// p = 0 is an underflow in the tool's file: shown as the floor, never as a plain zero.
export function fmtP(p) {
  if (p === null || p === undefined) return '–';
  if (p === 0) return '<1e-300';
  if (p >= 0.01) return p.toPrecision(3);
  return p.toExponential(2);
}

export function fmtNum(x, digits = 2) {
  return x === null || x === undefined ? '–' : x.toFixed(digits);
}

// Column header for p_adj: names the method so the table cannot be read as the other one.
export function pAdjHeader(method) {
  if (method === 'holm') return 'p_adj (Holm)';
  if (method === 'bh') return 'p_adj (BH)';
  return 'p_adj';
}

// ---- contrasts ------------------------------------------------------------------------------

// The preset "every cluster vs rest" is the empty list (contract section 5).
export const EVERY_VS_REST = [];

export const isRest = (b) => b === 'rest';

// The contrasts the tool will run: the empty list expands to one contrast per group.
export function effectiveContrasts(contrasts, groupIds) {
  if (contrasts.length) return contrasts;
  return groupIds.map((g) => ({ a: [g], b: 'rest' }));
}

// `within` text of a contrast label and of the table column: `leiden=3+4` (contract section 9).
export const withinText = (w) => `${w.column}=${w.ids.join('+') || '…'}`;

export function contrastLabel(c) {
  const base = `${c.a.join('+') || '…'} vs ${isRest(c.b) ? 'rest' : c.b.join('+') || '…'}`;
  return c.within ? `${base} in ${withinText(c.within)}` : base;
}

// Why a contrast cannot run, or null. Ids that are not in the store are reported as `missing`
// (stale: the store was rebuilt with other clusters), never dropped.
export function contrastStatus(c, groupIds) {
  const have = new Set(groupIds);
  const sides = isRest(c.b) ? [c.a] : [c.a, c.b];
  const missing = [...new Set(sides.flat().filter((g) => !have.has(g)))];
  const both = isRest(c.b) ? [] : c.a.filter((g) => c.b.includes(g));
  let error = null;
  if (!c.a.length) error = 'side a is empty';
  else if (!isRest(c.b) && !c.b.length) error = 'side b is empty';
  else if (both.length) error = `cluster ${both.join(', ')} is in both sides`;
  else if (c.within && !c.within.ids.length) error = 'Only inside: pick at least one id, or set the column to all cells';
  return { missing, error, ok: !missing.length && !error };
}

// Put a cluster on side `side` ('a' or 'b'); it is taken off the other side (no cluster in both).
export function toggleMember(c, side, id) {
  const other = side === 'a' ? 'b' : 'a';
  const cur = c[side];
  const on = Array.isArray(cur) && cur.includes(id);
  const next = { ...c };
  next[side] = on ? cur.filter((g) => g !== id) : [...(Array.isArray(cur) ? cur : []), id];
  if (Array.isArray(c[other])) next[other] = c[other].filter((g) => g !== id);
  return next;
}

// Switch side b between 'rest' and an explicit list. An explicit list starts empty.
export function setBRest(c, rest) {
  return { ...c, b: rest ? 'rest' : [] };
}

// A new contrast starts valid (side a = the first cluster, side b = rest); the user edits it from there.
export const newContrast = (ids) => ({ a: [ids[0]], b: 'rest' });

// Only inside: a column (null = all cells, the key is dropped) with no ids yet.
export function setWithinColumn(c, column) {
  const rest = { ...c };
  delete rest.within;
  return column ? { ...rest, within: { column, ids: [] } } : rest;
}

export function toggleWithinId(c, id) {
  const ids = c.within.ids;
  const next = ids.includes(id) ? ids.filter((x) => x !== id) : [...ids, id];
  return { ...c, within: { ...c.within, ids: next } };
}

// Warnings of a small side (`side a has 12 cells`, `side b holds 93 % of the cells`) are grouped into one notice; the rest stay as they are.
const SMALL_SIDE = /^contrast ".*?": side [ab] (has \d+ cells|holds \d+ % of the cells)/;
export function splitWarnings(list) {
  const small = [], other = [];
  for (const w of list || []) (SMALL_SIDE.test(w) ? small : other).push(w);
  return { small, other };
}

// ---- table query ----------------------------------------------------------------------------

// Table state -> query string of GET /api/data/markers/table (contract section 6). Defaults are omitted.
export function tableQuery(s) {
  const p = new URLSearchParams();
  if (s.contrast) p.set('contrast', s.contrast);
  if (s.offset) p.set('offset', String(s.offset));
  if (s.limit && s.limit !== 100) p.set('limit', String(s.limit));
  if (s.sort) { p.set('sort', s.sort); p.set('order', s.order || 'asc'); }
  if (s.q && s.q.trim()) p.set('q', s.q.trim());
  if (s.direction && s.direction !== 'both') p.set('direction', s.direction);
  if (finite(s.minAbsLog2fc) && s.minAbsLog2fc > 0) p.set('min_abs_log2fc', String(s.minAbsLog2fc));
  if (finite(s.maxPAdj) && s.maxPAdj < 1) p.set('max_p_adj', String(s.maxPAdj));
  if (finite(s.minPct) && s.minPct > 0) p.set('min_pct', String(s.minPct));
  if (s.testedOnly) p.set('tested', 'true');
  return p.toString();
}

const finite = (x) => typeof x === 'number' && Number.isFinite(x);

// Header click: a new column sorts ascending, the same column flips the order.
export function nextSort(s, key) {
  if (s.sort === key) return { sort: key, order: s.order === 'asc' ? 'desc' : 'asc' };
  return { sort: key, order: 'asc' };
}

// ---- volcano --------------------------------------------------------------------------------

// Axis domain: symmetric in log2 fold-change (both sides shown, also when only_pos: untested
// negative genes are drawn faded), y from 0 to the largest capped value.
export function volcanoDomain(log2fc, neglog, minLogfc) {
  let x = minLogfc || 0;
  for (const v of log2fc) if (v !== null && Math.abs(v) > x) x = Math.abs(v);
  let y = SIG_LINE;
  for (const v of neglog) if (v > y) y = v;
  return { x0: -x * 1.05, x1: x * 1.05, y0: 0, y1: y * 1.05 };
}

// Threshold lines: fold-change at min_logfc (both sides, or positive only), and p_adj 0.05.
export function volcanoLines(minLogfc, onlyPos) {
  const xs = onlyPos ? [minLogfc] : [-minLogfc, minLogfc];
  return { x: xs, y: SIG_LINE };
}

// Index of the point nearest to (x, y) in pixel space, or -1 when none is within maxDist.
export function nearestIndex(px, py, x, y, maxDist) {
  let best = -1, bd = maxDist * maxDist;
  for (let i = 0; i < px.length; i++) {
    const dx = px[i] - x, dy = py[i] - y, d = dx * dx + dy * dy;
    if (d <= bd) { bd = d; best = i; }
  }
  return best;
}

// ---- dot plot -------------------------------------------------------------------------------

export function clampTop(v) {
  const n = Math.round(Number(v));
  if (!Number.isFinite(n)) return TOP_DEFAULT;
  return Math.min(TOP_MAX, Math.max(1, n));
}

// Dot size: area proportional to the detection fraction (0..1). rMax is the radius at pct 1.
export function dotRadius(pct, rMax) {
  return rMax * Math.sqrt(Math.min(1, Math.max(0, pct)));
}

// Colour position per gene: the group mean over the highest group mean of that gene, in 0..1.
export function dotColourT(meanRow) {
  let hi = 0;
  for (const v of meanRow) if (v > hi) hi = v;
  return meanRow.map((v) => (hi > 0 ? v / hi : 0));
}

// Dot fill: light grey-blue at t = 0 to dark blue at t = 1 (one hue, readable in greyscale).
const DOT_LO = [236, 241, 246], DOT_HI = [0, 84, 147];
export function dotFill(t) {
  const k = Math.min(1, Math.max(0, t));
  const [r, g, b] = DOT_LO.map((v, i) => Math.round(v + (DOT_HI[i] - v) * k));
  return `rgb(${r}, ${g}, ${b})`;
}
