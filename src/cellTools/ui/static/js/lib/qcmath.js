// Pure functions of the QC screen: gates, live counting, histograms, scales and ticks.

// Every QC gate: the form field, the metric column it tests, and the comparison.
export const GATES = [
  { field: 'min_counts', col: 'total_counts', op: 'min' },
  { field: 'max_counts', col: 'total_counts', op: 'max' },
  { field: 'min_genes', col: 'n_genes', op: 'min' },
  { field: 'max_genes', col: 'n_genes', op: 'max' },
  { field: 'min_pct_mt', col: 'pct_mt', op: 'min' },
  { field: 'max_pct_mt', col: 'pct_mt', op: 'max', strict: true }, // pct_mt < v
  { field: 'min_complexity', col: 'complexity', op: 'min' },
];
export const METRICS = [
  { col: 'total_counts', label: 'UMIs per cell', digits: 0, log: true, off: 0 },
  { col: 'n_genes', label: 'genes per cell', digits: 0, log: true, off: 0 },
  { col: 'pct_mt', label: '% mito', digits: 2, log: false, off: 0.1 },
  { col: 'complexity', label: 'complexity', digits: 3, log: false, off: 0 },
];
export const gatesOf = (col) => GATES.filter((g) => g.col === col);

/** Numeric thresholds {field: number|null}; an `auto` takes the value the last run resolved. */
export function numericGates(qc, resolved = {}) {
  const out = {};
  for (const g of GATES) {
    const v = qc[g.field];
    out[g.field] = typeof v === 'number' ? v : v === 'auto' && typeof resolved[g.field] === 'number' ? resolved[g.field] : null;
  }
  return out;
}

/**
 * Count the cells that pass every gate. Fills `mask` (Uint8Array, 1 = kept) when given.
 * Returns {kept, removed, failedBy: {field: cells failing that gate}} (a cell can fail several).
 */
export function applyGates(cols, gates, mask) {
  const n = cols.total_counts.length;
  const active = GATES.filter((g) => gates[g.field] !== null && gates[g.field] !== undefined)
    .map((g) => ({ field: g.field, a: cols[g.col], t: gates[g.field], min: g.op === 'min', strict: !!g.strict }));
  const failedBy = Object.fromEntries(active.map((g) => [g.field, 0]));
  let kept = 0;
  for (let i = 0; i < n; i++) {
    let ok = 1;
    for (let j = 0; j < active.length; j++) {
      const g = active[j], v = g.a[i];
      const pass = g.min ? v >= g.t : g.strict ? v < g.t : v <= g.t;
      if (!pass) { failedBy[g.field]++; ok = 0; }
    }
    if (mask) mask[i] = ok;
    kept += ok;
  }
  return { kept, removed: n - kept, failedBy };
}

/** Axis transform of a metric: log10(v + off) when `log`, identity otherwise. */
export function makeTransform(log, off = 0) {
  return log
    ? { fwd: (v) => Math.log10(Math.max(v, 0) + off || 1e-9), inv: (t) => Math.pow(10, t) - off, log: true }
    : { fwd: (v) => v, inv: (t) => t, log: false };
}

/** Min and max of the finite values of an array, in transformed space. */
export function extent(a, tf) {
  let lo = Infinity, hi = -Infinity;
  for (let i = 0; i < a.length; i++) {
    const t = tf.fwd(a[i]);
    if (t < lo) lo = t;
    if (t > hi) hi = t;
  }
  return [lo, hi];
}

/** Counts in `nbins` equal bins of the transformed value over [lo, hi]; `mask` restricts to kept cells. */
export function histogram(a, tf, lo, hi, nbins, mask) {
  const h = new Uint32Array(nbins);
  const k = nbins / (hi - lo || 1);
  for (let i = 0; i < a.length; i++) {
    if (mask && !mask[i]) continue;
    let b = Math.floor((tf.fwd(a[i]) - lo) * k);
    if (b >= nbins) b = nbins - 1;
    if (b < 0) b = 0;
    h[b]++;
  }
  return h;
}

/** Value at quantile q (0..1) of an array (copy-sorts: call once, not per frame). */
export function quantile(a, q) {
  const s = Float64Array.from(a).sort();
  return s[Math.min(s.length - 1, Math.max(0, Math.round(q * (s.length - 1))))];
}

/** Median of the finite values (what rust/src/metrics.rs `median` does: even length averages the middle two). */
export function median(a) {
  const v = Float64Array.from(Array.from(a).filter(Number.isFinite)).sort();
  if (!v.length) return NaN;
  const m = v.length >> 1;
  return v.length % 2 ? v[m] : 0.5 * (v[m - 1] + v[m]);
}

/**
 * The value the tool's `auto` picks for a min/max gate on a count metric: the MAD bound
 * median -/+ 3 x 1.4826 x MAD on log1p(x), back-transformed with expm1 and floored at 0.
 * A zero MAD gives the median itself (rust/src/metrics.rs mad_lower_bound / mad_upper_bound).
 * Computed over ALL cells (the tool does not look at who passes).
 */
export function madBound(values, upper, k = 3) {
  const lg = Array.from(values, (x) => Math.log1p(x));
  const med = median(lg);
  if (!Number.isFinite(med)) return NaN;
  const mad = median(lg.map((x) => Math.abs(x - med)));
  const t = mad === 0 ? med : med + (upper ? 1 : -1) * k * 1.4826 * mad;
  return Math.max(0, Math.expm1(t));
}

/** Suggested value of every count gate: {min_counts, max_counts, min_genes, max_genes}. */
export function suggestedGates(cols) {
  return {
    min_counts: madBound(cols.total_counts, false), max_counts: madBound(cols.total_counts, true),
    min_genes: madBound(cols.n_genes, false), max_genes: madBound(cols.n_genes, true),
  };
}

/** Summary of % mito for the hint under its plot. */
export function mitoSummary(pct) {
  const s = Float64Array.from(pct).sort();
  const at = (q) => s[Math.min(s.length - 1, Math.max(0, Math.ceil(q * s.length) - 1))];
  const med = median(s);
  return { p95: at(0.95), p99: at(0.99), median: med, nucleiLike: med < 0.1 };
}

/** Round a dragged value to what the metric deserves (whole counts, 2 decimals for %, ...). */
export function roundTo(v, digits) {
  const f = Math.pow(10, digits);
  return Math.round(v * f) / f;
}

/** "Nice" tick values for a linear axis. */
export function niceTicks(lo, hi, target = 5) {
  const span = hi - lo;
  if (!(span > 0)) return [lo];
  const raw = span / target;
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 5, 10].map((m) => m * mag).find((s) => s >= raw);
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(+v.toPrecision(12));
  return out;
}

/** Ticks of a log axis given in transformed space (log10 of v + off); at most `maxN` of 1, 2, 5 x 10^k. */
export function logTicks(tlo, thi, off = 0, maxN = 7) {
  const vlo = Math.pow(10, tlo) - off, vhi = Math.pow(10, thi) - off;
  const make = (mult) => {
    const out = [];
    for (let k = Math.floor(tlo) - 1; k <= Math.ceil(thi); k++) {
      for (const m of mult) {
        const v = m * Math.pow(10, k);
        if (v >= vlo && v <= vhi) out.push(v);
      }
    }
    return out;
  };
  for (const mult of [[1, 2, 5], [1, 3], [1]]) { const t = make(mult); if (t.length <= maxN) return t; }
  return make([1]).filter((_, i) => i % 2 === 0);
}

/** 1200 -> "1.2k", 0.05 -> "0.05". */
export function fmt(v) {
  if (v === null || v === undefined || Number.isNaN(v)) return '';
  const a = Math.abs(v);
  if (a >= 1e6) return +(v / 1e6).toPrecision(3) + 'M';
  if (a >= 1e4) return +(v / 1e3).toPrecision(3) + 'k';
  if (a >= 1000) return String(Math.round(v));
  if (a >= 100) return String(+v.toPrecision(4));
  return String(+v.toPrecision(3));
}

/** What a cell is removed by, in the order of the server's `removed_by` categories (GET /api/data/qc/umap). */
export const REMOVED_BY = ['pass', 'min_genes', 'max_genes', 'min_counts', 'max_counts', 'min_complexity', 'min_pct_mt', 'max_pct_mt', 'several'];

/** Per cell: 0 = passes every gate, 1..7 = the one gate that removes it (index in REMOVED_BY), 8 = several. Same rule as the server. */
export function removedBy(cols, gates) {
  const n = cols.total_counts.length, out = new Uint8Array(n), failed = new Uint8Array(n);
  for (const g of GATES) {
    const t = gates[g.field];
    if (t === null || t === undefined) continue;
    const a = cols[g.col], code = REMOVED_BY.indexOf(g.field);
    for (let i = 0; i < n; i++) {
      const pass = g.op === 'min' ? a[i] >= t : g.strict ? a[i] < t : a[i] <= t;
      if (!pass) { failed[i]++; out[i] = code; }
    }
  }
  for (let i = 0; i < n; i++) if (failed[i] > 1) out[i] = 8;
  return out;
}
