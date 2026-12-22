// QC screen card: a UMAP of ALL cells coloured by what the current gates do to them. The layout is computed once
// on demand (an Explore job, never part of the analysis); the colouring is recomputed here from the metrics and the
// gates as they are edited, so dragging a gate never needs a new layout.
import { html, useState, useMemo } from '../vendor.js';
import { state } from '../store.js';
import { api } from '../api.js';
import { startJob, cancelJob } from '../actions.js';
import { useData, Segmented } from '../ui.js';
import { useCanvas, lin } from '../lib/chart.js';
import { REMOVED_BY, removedBy, quantile, fmt } from '../lib/qcmath.js';
import { REMOVED_BY_COLOURS, sequentialLut, packRgb, viridisCss } from '../lib/palette.js';

const METRICS = ['total_counts', 'n_genes', 'pct_mt'];

function Scatter({ d, by, codes }) {
  const lut = useMemo(sequentialLut, []);
  const colours = useMemo(() => REMOVED_BY.map((k) => packRgb(REMOVED_BY_COLOURS[k])), []);
  const cmax = useMemo(() => (by === 'removed_by' ? 1 : Math.max(1e-9, quantile(d.cols[by], 0.99))), [d, by]);
  const draw = (ctx, w, h) => {
    const X = d.cols.x, Y = d.cols.y;
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let i = 0; i < X.length; i++) { if (X[i] < x0) x0 = X[i]; if (X[i] > x1) x1 = X[i]; if (Y[i] < y0) y0 = Y[i]; if (Y[i] > y1) y1 = Y[i]; }
    const m = 12, s = Math.min((w - 2 * m) / (x1 - x0), (h - 2 * m) / (y1 - y0));   // equal axes
    const fx = lin(x0, x1, (w - s * (x1 - x0)) / 2, (w + s * (x1 - x0)) / 2), fy = lin(y0, y1, (h + s * (y1 - y0)) / 2, (h - s * (y1 - y0)) / 2);
    const dpr = window.devicePixelRatio || 1, W = Math.round(w * dpr), H = Math.round(h * dpr);
    const img = new ImageData(W, H), buf = new Uint32Array(img.data.buffer), sz = dpr > 1.5 ? 3 : 2;
    const C = d.cols[by];
    // two passes: the cells that pass first, the removed ones on top
    for (let pass = 0; pass < 2; pass++) {
      for (let i = 0; i < X.length; i++) {
        if (by === 'removed_by') { if ((codes[i] === 0) !== (pass === 0)) continue; } else if (pass === 1) continue;
        const cx = Math.round(fx(X[i]) * dpr), cy = Math.round(fy(Y[i]) * dpr);
        if (cx < 0 || cy < 0 || cx > W - sz || cy > H - sz) continue;
        const col = by === 'removed_by' ? colours[codes[i]] : lut[Math.min(255, Math.round((C[i] / cmax) * 255))];
        for (let a = 0; a < sz; a++) for (let b = 0; b < sz; b++) buf[(cy + a) * W + cx + b] = col;
      }
    }
    const off = document.createElement('canvas'); off.width = W; off.height = H;
    off.getContext('2d').putImageData(img, 0, 0);
    ctx.drawImage(off, 0, 0, w, h);
  };
  const ref = useCanvas(draw, [d, by, codes]);
  return html`<canvas ref=${ref} class="plot square" role="img" aria-label=${'UMAP of all cells coloured by ' + by}></canvas>`;
}

/** gates: numericGates(...) of the edited parameters; hasRun: qc has a run (the join needs its table). */
export function QcView({ phase, gates, hasRun }) {
  const [by0, setBy] = useState('removed_by');
  const view = state.wf.qc_view;
  const job = state.job;
  const computing = !!job && job.state === 'running' && job.phase === phase && job.kind === 'explore';
  const busy = !!job && job.state === 'running';
  const lay = useData(() => (view && hasRun ? api.columns(phase, 'umap') : null), [view && view.finished, hasRun, state.dataVersion]);
  const d = lay.data;
  // metrics and gates are in hand: recolour here, no request, no new layout
  const codes = useMemo(() => (d ? removedBy(d.cols, gates) : null), [d, JSON.stringify(gates)]);
  const counts = useMemo(() => {
    const c = new Array(REMOVED_BY.length).fill(0);
    if (codes) for (let i = 0; i < codes.length; i++) c[codes[i]]++;
    return c;
  }, [codes]);
  const learn = html`<span class="muted">umap-learn starts a new process: about 10 s importing, numba compiles its functions, then the fit; expect from half a minute to a minute (longer on a busy machine). It uses every cell, the default features (30 PCs) and the run seed; it does not depend on the gates, so editing a gate only recolours it.</span>`;
  const button = (label) => html`<button type="button" class="primary" disabled=${busy || !hasRun} title=${hasRun ? '' : 'run qc first'} onClick=${() => startJob(phase, 'explore')}>${label}</button>`;
  const cancel = computing ? html`<button type="button" class="danger" onClick=${cancelJob}>Cancel</button>` : null;
  if (!view || !hasRun || lay.err) {
    return html`<section class="plotbox"><header><b>Removed cells on a UMAP</b> <span class="muted">a diagnostic; it never changes the analysis</span></header>
      <p class="muted" style="margin:0 0 8px">Does a threshold cut a real population or only debris? Lay out all cells and see which gate removes each one.</p>
      <div class="explore-box">${computing ? html`<span role="status">Computing the layout of all cells...</span>` : button('Show removed cells on a UMAP')} ${cancel}</div>
      <p style="margin:8px 0 0">${learn}</p>
      ${lay.err ? html`<div class="note note-error">${lay.err}</div>` : null}</section>`;
  }
  if (!d || !codes) return html`<section class="plotbox"><header><b>Removed cells on a UMAP</b></header><p class="muted">Loading...</p></section>`;
  const by = by0 === 'removed_by' || d.cols[by0] ? by0 : 'removed_by';
  const removed = d.n - counts[0];
  return html`<section class="plotbox"><header><b>Removed cells on a UMAP</b> colour by
    <${Segmented} label="colour" value=${by} onChange=${setBy} options=${[['removed_by', 'removed by'], ...METRICS.map((m) => [m, m])]} /></header>
    <p class="muted">${d.n.toLocaleString()} cells; with the gates as edited ${removed.toLocaleString()} are removed (${(100 * removed / d.n).toFixed(1)}%). Drag a gate on the plots above and this recolours at once.</p>
    ${view.current === false ? html`<div class="note note-warn" role="status">This layout was computed from another input or seed than the current settings; compute it again.</div>` : null}
    <${Scatter} d=${d} by=${by} codes=${codes} />
    ${by === 'removed_by'
      ? html`<div class="legend wrap">${REMOVED_BY.map((k, i) => (counts[i] ? html`<span class="sw"><i style=${'background:' + REMOVED_BY_COLOURS[k]}></i>${k === 'pass' ? 'passes' : k} ${counts[i].toLocaleString()}</span>` : null))}</div>`
      : html`<div class="legend"><span>${by}</span><span class="ramp" style=${'background:' + viridisCss()}></span><span>0</span><span>\u2265 ${fmt(quantile(d.cols[by], 0.99))}</span></div>`}
    <div class="explore-box" style="margin-top:8px">${computing ? html`<span role="status">Computing the layout of all cells...</span>` : button('Recompute layout')} ${cancel}</div>
    <p style="margin:6px 0 0">${learn}</p>
  </section>`;
}
