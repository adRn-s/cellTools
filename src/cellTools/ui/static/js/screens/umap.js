// UMAP screen: the embedding coloured by cluster or by a QC metric.
import { html, useState, useMemo } from '../vendor.js';
import { state } from '../store.js';
import { api } from '../api.js';
import { useData, Empty, Segmented } from '../ui.js';
import { useCanvas, lin } from '../lib/chart.js';
import { quantile, fmt } from '../lib/qcmath.js';
import { CAT, sequentialLut, packRgb, viridisCss } from '../lib/palette.js';
import { qcPhase, doubletsOn } from '../lib/phase.js';

function Cloud({ d, by }) {
  const lut = useMemo(sequentialLut, []);
  const cat = by === 'cluster';
  const cmax = useMemo(() => (cat || !d.cols[by] ? 1 : Math.max(1e-9, quantile(d.cols[by], 0.99))), [d, by]);
  const draw = (ctx, w, h) => {
    const X = d.cols.x, Y = d.cols.y;
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let i = 0; i < X.length; i++) { if (X[i] < x0) x0 = X[i]; if (X[i] > x1) x1 = X[i]; if (Y[i] < y0) y0 = Y[i]; if (Y[i] > y1) y1 = Y[i]; }
    const m = 12, s = Math.min((w - 2 * m) / (x1 - x0), (h - 2 * m) / (y1 - y0));   // equal axes
    const fx = lin(x0, x1, (w - s * (x1 - x0)) / 2, (w + s * (x1 - x0)) / 2), fy = lin(y0, y1, (h + s * (y1 - y0)) / 2, (h - s * (y1 - y0)) / 2);
    const dpr = window.devicePixelRatio || 1, W = Math.round(w * dpr), H = Math.round(h * dpr);
    const img = new ImageData(W, H), buf = new Uint32Array(img.data.buffer), sz = dpr > 1.5 ? 3 : 2;
    const colors = CAT.map((c) => packRgb(c));
    const C = d.cols[by];
    for (let i = 0; i < X.length; i++) {
      const cx = Math.round(fx(X[i]) * dpr), cy = Math.round(fy(Y[i]) * dpr);
      if (cx < 0 || cy < 0 || cx > W - sz || cy > H - sz) continue;
      const col = cat ? colors[C[i] % colors.length] : lut[Math.min(255, Math.round((C[i] / cmax) * 255))];
      for (let a = 0; a < sz; a++) for (let b = 0; b < sz; b++) buf[(cy + a) * W + cx + b] = col;
    }
    const off = document.createElement('canvas'); off.width = W; off.height = H;
    off.getContext('2d').putImageData(img, 0, 0);
    ctx.drawImage(off, 0, 0, w, h);
  };
  const ref = useCanvas(draw, [d, by]);
  return html`<canvas ref=${ref} class="plot square" role="img" aria-label=${'UMAP coloured by ' + by}></canvas>`;
}

export function UmapScreen({ phase }) {
  const has = !!state.wf.runs[phase];
  const [by0, setBy] = useState('cluster');
  const emb = useData(() => (has ? api.columns(phase, 'embedding') : null), [has, state.dataVersion]);
  const learn = (state.wf.parameters[phase] || {}).engine === 'umap-learn';
  if (!has) return html`<${Empty}><h3>Run umap to see the layout</h3><p>The layout is for display only; it does not change the clusters.</p>
    ${learn ? html`<p class="muted">Every Run pays the start-up, not only the first: umap-learn starts a new process each time, spends about 10 s importing, then numba compiles its functions before the fit. Expect from half a minute to a minute (longer on a busy machine) for a layout of 5-10k cells. The fit itself takes a few seconds.</p>` : null}</${Empty}>`;
  if (emb.err) return html`<div class="note note-error">${emb.err}</div>`;
  if (!emb.data) return html`<${Empty}>Loading...</${Empty}>`;
  const d = emb.data;
  const metrics = ['total_counts', 'n_genes', 'pct_mt', 'n_fragments', 'TSS_enrichment', 'FRiP', 'nucleosome_ratio'].filter((m) => d.cols[m]);
  const by = d.cols[by0] ? by0 : metrics[0];
  const cats = d.categories.cluster || [];
  const qcIn = ((state.wf.tool_decisions[qcPhase(phase)] || {}).counts || {}).cells_in;
  return html`<section class="plotbox"><header><b>UMAP</b> colour by
    <${Segmented} label="colour" value=${by} onChange=${setBy} options=${[...(d.cols.cluster ? [['cluster', 'cluster']] : []), ...metrics.map((m) => [m, m])]} /></header>
    <p class="muted">${d.n.toLocaleString()} cells${qcIn ? ` of ${qcIn.toLocaleString()}` : ''}: only the cells that passed QC${doubletsOn(state.wf, phase) ? ' and doublet removal' : ''} are in the embedding.</p>
    <${Cloud} d=${d} by=${by} />
    ${by === 'cluster'
      ? html`<div class="legend wrap">${cats.map((c, i) => html`<span class="sw"><i style=${'background:' + CAT[i % CAT.length]}></i>${c}</span>`)}</div>`
      : html`<div class="legend"><span>${by}</span><span class="ramp" style=${'background:' + viridisCss()}></span><span>0</span><span>≥ ${fmt(quantile(d.cols[by], 0.99))}</span></div>`}
  </section>`;
}
