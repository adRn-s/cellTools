// QC screen: distributions and a UMI-vs-genes scatter with draggable gate lines, live counter.
import { html, useState, useMemo, useRef, useEffect } from '../vendor.js';
import { state } from '../store.js';
import { api } from '../api.js';
import { setParam, flush } from '../actions.js';
import { Segmented } from '../ui.js';
import { phaseFields, describeField } from '../lib/fields.js';
import { useCanvas, useLineDrag, drawAxes, drawLine, lin, labelTicks } from '../lib/chart.js';
import { GATES, METRICS, gatesOf, numericGates, applyGates, makeTransform, extent, histogram, quantile, roundTo, suggestedGates, mitoSummary, niceTicks, logTicks, fmt } from '../lib/qcmath.js';
import { sequentialLut, viridisCss, packRgb, KEPT } from '../lib/palette.js';
import { QcView } from '../components/qcview.js';

const BOX = (w, h) => ({ l: 54, r: w - 10, t: 8, b: h - 36 });
const nullable = (phase, field) => describeField(phaseFields(state.schema, phase).find((f) => f.name === field).spec).nullable;
const word = (g) => (g.op === 'min' ? 'min' : 'max');

/** Set a gate from a drag, keeping min <= max on the same metric. */
function dragSet(phase, g, v, gates) {
  const mate = gatesOf(g.col).find((o) => o.op !== g.op);
  const m = mate && gates[mate.field];
  if (m !== null && m !== undefined) v = g.op === 'min' ? Math.min(v, m) : Math.max(v, m);
  setParam(phase, g.field, Math.max(0, v));
}

function SuggestChips({ phase, col, qc, sugg, locked }) {
  return html`<span class="gate-chips">${gatesOf(col).map((g) => {
    const v = sugg[g.field];
    if (!Number.isFinite(v)) return null;
    const set = qc[g.field] === 'auto';
    return html`<button type="button" class="chip chip-suggest" disabled=${locked || set} title=${'what auto would pick: MAD bound on log1p, all cells. Sets the field to auto (not to the number).'}
      onClick=${() => setParam(phase, g.field, 'auto', { immediate: true })}>${set ? 'auto set: ' : 'auto would be '}${word(g)} ${fmt(v)}${set ? '' : ' \u00b7 use'}</button>`;
  })}</span>`;
}

function MitoNote({ pct }) {
  const s = useMemo(() => mitoSummary(pct), [pct]);
  return html`<p class="mito-note muted">95% of cells are below ${fmt(s.p95)}% mito, 99% below ${fmt(s.p99)}% (median ${fmt(s.median)}%). The tool has no auto for this gate.
    ${s.nucleiLike ? html`<b>Median near 0: this looks like nuclei, a mito gate does little.</b>` : ''}</p>`;
}

function GateChips({ phase, col, gates, qc, cols }) {
  return html`<span class="gate-chips">${gatesOf(col).map((g) => {
    const raw = qc[g.field];
    if (raw === null || raw === undefined) {
      return html`<button type="button" class="chip chip-add" title=${'add the ' + g.field + ' gate'} disabled=${state.wf.status[phase] === 'locked'}
        onClick=${() => setParam(phase, g.field, roundTo(quantile(cols[col], g.op === 'min' ? 0.01 : 0.99), METRICS.find((m) => m.col === col).digits), { immediate: true })}>+ ${g.field}</button>`;
    }
    return html`<span class="chip chip-gate">${g.field} ${raw === 'auto' ? 'auto' + (gates[g.field] !== null ? ' ' + fmt(gates[g.field]) : '') : fmt(raw)}
      ${nullable(phase, g.field) && html`<button type="button" class="x" aria-label=${'remove ' + g.field} disabled=${state.wf.status[phase] === 'locked'} onClick=${() => setParam(phase, g.field, null, { immediate: true })}>×</button>`}</span>`;
  })}</span>`;
}

function HistPlot({ phase, m, cols, mask, gates, qc, mode, log, locked, sugg }) {
  const a = cols[m.col];
  const tf = useMemo(() => makeTransform(log, m.off), [log, m.col]);
  const [lo, hi] = useMemo(() => { const [l, h] = extent(a, tf); const pad = (h - l) * 0.03; return [l - pad, h + pad]; }, [a, tf]);
  const nb = 60;
  const before = useMemo(() => histogram(a, tf, lo, hi, nb, null), [a, tf, lo, hi]);
  const after = mode === 'after' ? histogram(a, tf, lo, hi, nb, mask) : null;
  const geo = useRef(null);
  const draw = (ctx, w, h, th) => {
    const box = BOX(w, h);
    const x = lin(lo, hi, box.l, box.r);
    const ymax = Math.max(...before) * 1.05 || 1;
    const y = lin(0, ymax, box.b, box.t);
    const xt = tf.log ? logTicks(lo, hi, m.off, Math.floor((w - 56) / 48)).map((v) => ({ v: tf.fwd(v), label: fmt(v) })) : labelTicks(niceTicks(lo, hi, 5));
    drawAxes(ctx, box, { f: x, ticks: xt }, { f: y, ticks: labelTicks(niceTicks(0, ymax, 3)) }, th, { xlabel: m.label, ylabel: 'cells' });
    const bw = (box.r - box.l) / nb;
    const bars = (hist, color) => { ctx.fillStyle = color; hist.forEach((c, i) => { if (c) ctx.fillRect(box.l + i * bw + 0.5, y(c), Math.max(1, bw - 1), box.b - y(c)); }); };
    bars(before, mode === 'after' ? th.ghost : th.kept);
    if (after) bars(after, th.kept);
    // shade what the gates remove
    const lines = [];
    ctx.fillStyle = th.removed + '22';
    for (const g of gatesOf(m.col)) {
      const v = gates[g.field];
      if (v === null || v === undefined) continue;
      const px = Math.max(box.l, Math.min(box.r, x(tf.fwd(v))));
      if (g.op === 'min') ctx.fillRect(box.l, box.t, px - box.l, box.b - box.t); else ctx.fillRect(px, box.t, box.r - px, box.b - box.t);
      lines.push({ g, px, v });
    }
    for (const L of lines) {
      const auto = qc[L.g.field] === 'auto';
      drawLine(ctx, box, true, L.px, th.removed, `${word(L.g)} ${auto ? 'auto ' : ''}${fmt(L.v)}`, { align: L.g.op === 'min' ? 'left' : 'right', dash: auto ? [5, 3] : [] });
    }
    // what `auto` would pick: dashed, other colour, not draggable (set it to auto with its chip)
    for (const g of gatesOf(m.col)) {
      const v = sugg && sugg[g.field];
      if (typeof v !== 'number' || !Number.isFinite(v) || qc[g.field] === 'auto') continue;
      drawLine(ctx, box, true, Math.max(box.l, Math.min(box.r, x(tf.fwd(v)))), th.suggest, `auto ${word(g)} ${fmt(v)}`, { align: g.op === 'min' ? 'left' : 'right', dash: [6, 4], row: g.op === 'min' ? 1 : 2, grip: false });
    }
    geo.current = { lines, x, tf, box };
    ctx.canvas.dataset.suggest = JSON.stringify(Object.fromEntries(gatesOf(m.col).filter((g) => sugg && Number.isFinite(sugg[g.field])).map((g) => [g.field, sugg[g.field]])));
    ctx.canvas.dataset.lines = JSON.stringify(lines.map((L) => ({ field: L.g.field, px: L.px })));  // read by the e2e test
  };
  const ref = useCanvas(draw, [a, tf, mode, mask, JSON.stringify(gates), JSON.stringify(qc), JSON.stringify(sugg), lo, hi]);
  const api_ = useRef(null);
  api_.current = {
    hit: (px) => {
      const G = geo.current;
      if (!G || locked) return null;
      const near = G.lines.filter((L) => Math.abs(L.px - px) < 7).sort((p, q) => Math.abs(p.px - px) - Math.abs(q.px - px))[0];
      return near ? { id: near.g, cursor: 'ew-resize' } : null;
    },
    move: (g, px) => {
      const G = geo.current;
      dragSet(phase, g, roundTo(G.tf.inv(G.x.inv(Math.max(G.box.l, Math.min(G.box.r, px)))), METRICS.find((q) => q.col === g.col).digits), gates);
    },
    end: () => flush(),
  };
  useLineDrag(ref, api_);
  return html`<canvas ref=${ref} class="plot" aria-label=${'distribution of ' + m.col} role="img"></canvas>`;
}

function ScatterPlot({ phase, cols, order, mask, gates, qc, mode, logs, locked }) {
  const geo = useRef(null);
  const lut = useMemo(sequentialLut, []);
  const mtMax = useMemo(() => Math.max(1, quantile(cols.pct_mt, 0.99)), [cols]);
  const tfx = makeTransform(logs.total_counts, 0), tfy = makeTransform(logs.n_genes, 0);
  const ext = useMemo(() => { const [a, b] = extent(cols.total_counts, tfx); const [c, d] = extent(cols.n_genes, tfy); return { a, b, c, d }; }, [cols, logs.total_counts, logs.n_genes]);
  const draw = (ctx, w, h, th) => {
    const box = BOX(w, h);
    const padx = (ext.b - ext.a) * 0.03, pady = (ext.d - ext.c) * 0.03;
    const x = lin(ext.a - padx, ext.b + padx, box.l, box.r);
    const y = lin(ext.c - pady, ext.d + pady, box.b, box.t);
    const xt = tfx.log ? logTicks(ext.a - padx, ext.b + padx).map((v) => ({ v: tfx.fwd(v), label: fmt(v) })) : labelTicks(niceTicks(ext.a, ext.b, 6));
    const yt = tfy.log ? logTicks(ext.c - pady, ext.d + pady).map((v) => ({ v: tfy.fwd(v), label: fmt(v) })) : labelTicks(niceTicks(ext.c, ext.d, 5));
    drawAxes(ctx, box, { f: x, ticks: xt }, { f: y, ticks: yt }, th, { xlabel: 'UMIs per cell (total_counts)', ylabel: 'genes per cell (n_genes)' });
    // points: written straight into a pixel buffer (100k cells in a few ms)
    const dpr = window.devicePixelRatio || 1;
    const W = Math.round(w * dpr), H = Math.round(h * dpr);
    const img = new ImageData(W, H), buf = new Uint32Array(img.data.buffer);
    const ghost = packRgb('#8a8a8a', 90), sz = dpr > 1.5 ? 3 : 2;
    const X = cols.total_counts, Y = cols.n_genes, C = cols.pct_mt;
    const px = new Float32Array(2);
    const put = (i, color) => {
      const cx = Math.round(x(tfx.fwd(X[i])) * dpr), cy = Math.round(y(tfy.fwd(Y[i])) * dpr);
      if (cx < box.l * dpr || cx > box.r * dpr - sz || cy < box.t * dpr || cy > box.b * dpr - sz) return;
      for (let dy = 0; dy < sz; dy++) for (let dx = 0; dx < sz; dx++) buf[(cy + dy) * W + cx + dx] = color;
    };
    if (mode === 'after') for (let k = 0; k < order.length; k++) { const i = order[k]; if (!mask[i]) put(i, ghost); }
    for (let k = 0; k < order.length; k++) {
      const i = order[k];
      if (mode === 'after' && !mask[i]) continue;
      put(i, lut[Math.min(255, Math.round((C[i] / mtMax) * 255))]);
    }
    const off = document.createElement('canvas'); off.width = W; off.height = H;
    off.getContext('2d').putImageData(img, 0, 0);
    ctx.drawImage(off, 0, 0, w, h);
    const lines = [];
    for (const g of GATES) {
      const v = gates[g.field];
      if (v === null || v === undefined) continue;
      if (g.col === 'total_counts') lines.push({ g, vertical: true, px: x(tfx.fwd(v)), v });
      else if (g.col === 'n_genes') lines.push({ g, vertical: false, px: y(tfy.fwd(v)), v });
      else if (g.col === 'complexity') {   // genes = UMIs^c: a curve, not draggable here
        ctx.save(); ctx.strokeStyle = th.removed; ctx.lineWidth = 1.5; ctx.setLineDash([2, 3]); ctx.beginPath();
        for (let k = 0; k <= 40; k++) {
          const t = ext.a + ((ext.b - ext.a) * k) / 40, tc = tfx.inv(t), gv = Math.pow(tc, v);
          const X1 = x(t), Y1 = y(tfy.fwd(gv));
          if (Y1 >= box.t && Y1 <= box.b) (k ? ctx.lineTo(X1, Y1) : ctx.moveTo(X1, Y1)); else ctx.moveTo(X1, Y1);
        }
        ctx.stroke(); ctx.restore();
      }
    }
    ctx.save(); ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    for (const L of lines) drawLine(ctx, box, L.vertical, L.px, th.removed, `${word(L.g)} ${fmt(L.v)}`, { align: L.g.op === 'min' ? 'left' : 'right', dash: qc[L.g.field] === 'auto' ? [5, 3] : [] });
    ctx.restore();
    geo.current = { lines, x, y, box };
    ctx.canvas.dataset.lines = JSON.stringify(lines.map((L) => ({ field: L.g.field, px: L.px, vertical: L.vertical })));
  };
  const ref = useCanvas(draw, [cols, order, mask, mode, JSON.stringify(gates), JSON.stringify(qc), logs.total_counts, logs.n_genes]);
  const api_ = useRef(null);
  api_.current = {
    hit: (px, py) => {
      const G = geo.current;
      if (!G || locked) return null;
      const near = G.lines.map((L) => ({ L, d: Math.abs(L.px - (L.vertical ? px : py)) })).filter((o) => o.d < 7).sort((p, q) => p.d - q.d)[0];
      return near ? { id: near.L, cursor: near.L.vertical ? 'ew-resize' : 'ns-resize' } : null;
    },
    move: (L, px, py) => {
      const G = geo.current, g = L.g;
      const t = L.vertical ? G.x.inv(Math.max(G.box.l, Math.min(G.box.r, px))) : G.y.inv(Math.max(G.box.t, Math.min(G.box.b, py)));
      dragSet(phase, g, roundTo((L.vertical ? tfx : tfy).inv(t), 0), gates);
    },
    end: () => flush(),
  };
  useLineDrag(ref, api_);
  return html`<div class="scatter">
    <canvas ref=${ref} class="plot tall" role="img" aria-label="UMIs versus genes per cell, coloured by percent mitochondrial"></canvas>
    <div class="legend"><span>% mito</span><span class="ramp" style=${'background:' + viridisCss()}></span><span>0</span><span>≥ ${fmt(mtMax)}</span></div>
  </div>`;
}

export function QcScreen({ phase }) {
  const wf = state.wf;
  const [cols, setCols] = useState(null);
  const [err, setErr] = useState('');
  const [mode, setMode] = useState('before');
  const [logs, setLogs] = useState({ total_counts: true, n_genes: true, pct_mt: false, complexity: false });
  const hasRun = !!wf.runs[phase];
  useEffect(() => {
    if (!hasRun) { setCols(null); return; }
    let live = true;
    api.columns(phase, 'cells').then((d) => { if (live) { setCols(d.cols); setErr(''); } }, (e) => live && setErr(e.message));
    return () => { live = false; };
  }, [hasRun, state.dataVersion]);
  const order = useMemo(() => cols && Uint32Array.from({ length: cols.pct_mt.length }, (_, i) => i).sort((p, q) => cols.pct_mt[p] - cols.pct_mt[q]), [cols]);
  const mask = useMemo(() => cols && new Uint8Array(cols.pct_mt.length), [cols]);
  const sugg = useMemo(() => (cols ? suggestedGates(cols) : {}), [cols]);
  const gates = numericGates(wf.parameters[phase], wf.runs[phase] ? wf.runs[phase].resolved : {});
  if (!hasRun) return html`<div class="empty"><h3>Run QC once to see the cells</h3><p>Mouse data: set <code>mt_prefix</code> to <code>mt-</code> (human: <code>MT-</code>) in the form first, a wrong prefix gives 0% mito for every cell. The per-cell metrics (UMIs, genes, % mito, complexity) come from the first run of <code>cellQC-rna</code>; they do not depend on the thresholds. After that you can drag the gate lines and see how many cells each choice keeps, then Run again to apply them.</p></div>`;
  if (err) return html`<div class="note note-error">${err}</div>`;
  if (!cols) return html`<div class="empty">Loading cells...</div>`;
  const stats = applyGates(cols, gates, mask);
  const n = cols.pct_mt.length;
  const locked = wf.status[phase] === 'locked';
  const last = (wf.tool_decisions[phase] || {}).counts;
  const failing = Object.entries(stats.failedBy).filter(([, c]) => c > 0);
  return html`<div class="qc">
    <div class="counter" role="status" aria-live="polite">
      <div><b class="big">${stats.kept.toLocaleString()}</b> cells kept</div>
      <div><b class="big removed">${stats.removed.toLocaleString()}</b> removed <span class="muted">(${((100 * stats.removed) / n).toFixed(1)}% of ${n.toLocaleString()})</span></div>
      ${last && html`<div class="muted">last run: ${last.cells_pass.toLocaleString()} of ${last.cells_in.toLocaleString()} passed (${Object.entries(last.failed_by || {}).map(([f, c]) => `${f} ${c}`).join(', ') || 'no gate failed'})</div>`}
      <div class="muted fails">${failing.length ? 'failing a gate: ' + failing.map(([f, c]) => `${f} ${c}`).join(', ') : 'no cell fails a gate'}</div>
      <${Segmented} label="before or after the gates" value=${mode} onChange=${setMode} options=${[['before', 'Before'], ['after', 'After']]} />
    </div>
    <div class="hist-grid">${METRICS.map((m) => html`<section class="plotbox" key=${m.col}>
      <header><${GateChips} phase=${phase} col=${m.col} gates=${gates} qc=${wf.parameters[phase]} cols=${cols} />
        ${m.col !== 'complexity' && html`<label class="toggle"><input type="checkbox" checked=${logs[m.col]} onChange=${(e) => setLogs({ ...logs, [m.col]: e.target.checked })} /> log</label>`}</header>
      ${(m.col === 'total_counts' || m.col === 'n_genes') && html`<${SuggestChips} phase=${phase} col=${m.col} qc=${wf.parameters[phase]} sugg=${sugg} locked=${locked} />`}
      <${HistPlot} phase=${phase} m=${m} cols=${cols} mask=${mask} gates=${gates} qc=${wf.parameters[phase]} mode=${mode} log=${logs[m.col]} locked=${locked} sugg=${sugg} />
      ${m.col === 'pct_mt' && html`<${MitoNote} pct=${cols.pct_mt} />`}
    </section>`)}</div>
    <p class="legend-line"><span><span class="dash"></span>dashed green line: the value <code>auto</code> would pick (MAD bound on log1p, 3 x 1.4826 x MAD, over all cells of the last QC run). Not draggable; <b>use</b> sets the gate to <code>auto</code>, so it follows the data.</span></p>
    <section class="plotbox"><header><b>UMIs vs genes</b><span class="muted"> coloured by % mito; dashed curve = complexity gate</span></header>
      <${ScatterPlot} phase=${phase} cols=${cols} order=${order} mask=${mask} gates=${gates} qc=${wf.parameters[phase]} mode=${mode} logs=${logs} locked=${locked} />
    </section>
    ${state.session.modality === 'rna' && html`<${QcView} phase=${phase} gates=${gates} hasRun=${hasRun} />`} <!-- the all-cells layout is an RNA explore job -->
    <p class="muted hint">Dragging a line edits the form, not the data: press Run to apply the gates. ${locked ? 'The phase is locked: reopen it to move lines.' : ''}</p>
  </div>`;
}
