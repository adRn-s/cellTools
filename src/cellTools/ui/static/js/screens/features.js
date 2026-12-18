// Features screen: the scree plot with the PC-count markers and a draggable "use N PCs" line.
import { html, useRef } from '../vendor.js';
import { state } from '../store.js';
import { api } from '../api.js';
import { setParam, flush } from '../actions.js';
import { useData, Empty } from '../ui.js';
import { useCanvas, useLineDrag, drawAxes, drawLine, lin, labelTicks } from '../lib/chart.js';
import { niceTicks, fmt } from '../lib/qcmath.js';
import { CAT } from '../lib/palette.js';

const pick = (row, keys) => { for (const k of keys) if (k in row) return row[k]; return undefined; };
const MARKS = [['n_pcs_elbow', 'elbow', CAT[1], [6, 3]], ['n_pcs_asymptote', 'asymptote', CAT[2], [2, 3]], ['n_pcs_jackstraw', 'jackstraw', CAT[3], [10, 3, 2, 3]]];

function Scree({ phase, rows, diag, alpha }) {
  const wf = state.wf;
  const nPcs = rows.length;
  const use = wf.parameters[phase].use_pcs;
  const useN = typeof use === 'number' ? use : typeof use === 'string' && diag['n_pcs_' + use.split('-')[1]] ? diag['n_pcs_' + use.split('-')[1]] : nPcs;
  const geo = useRef(null);
  const vals = rows.map((r) => pick(r, ['variance_ratio', 'variance', 'var_ratio']));
  const pv = rows.map((r) => pick(r, ['jackstraw_p', 'jackstraw', 'p']));
  const draw = (ctx, w, h, th) => {
    const box = { l: 52, r: w - 12, t: 14, b: h - 38 };
    const x = lin(0.5, nPcs + 0.5, box.l, box.r);
    const ymax = Math.max(...vals) * 1.08;
    const y = lin(0, ymax, box.b, box.t);
    drawAxes(ctx, box, { f: x, ticks: labelTicks(niceTicks(1, nPcs, 10)) }, { f: y, ticks: labelTicks(niceTicks(0, ymax, 5), (v) => (v * 100).toFixed(1) + '%') }, th, { xlabel: 'principal component', ylabel: 'variance explained' });
    ctx.strokeStyle = th.fg; ctx.lineWidth = 1.5; ctx.beginPath();
    vals.forEach((v, i) => (i ? ctx.lineTo(x(i + 1), y(v)) : ctx.moveTo(x(i + 1), y(v)))); ctx.stroke();
    vals.forEach((v, i) => {
      const sig = pv[i] === undefined || pv[i] < alpha;
      ctx.beginPath(); ctx.arc(x(i + 1), y(v), 3.5, 0, 7);
      ctx.fillStyle = sig ? th.kept : th.bg; ctx.fill(); ctx.strokeStyle = th.kept; ctx.lineWidth = 1.5; ctx.stroke();
    });
    // suggestions of select_pcs
    MARKS.forEach(([k, name, col, dash], j) => {
      const n = diag[k];
      if (typeof n !== 'number') return;
      drawLine(ctx, box, true, x(n), col, `${name} ${n}`, { dash, align: 'left', row: j + 1 });
    });
    const px = x(useN);
    drawLine(ctx, box, true, px, th.fg, `use ${useN} PCs`, { align: useN > nPcs * 0.8 ? 'right' : 'left', active: true });
    geo.current = { px, x, box };
    ctx.canvas.dataset.lines = JSON.stringify([{ field: 'use_pcs', px }]);
  };
  const ref = useCanvas(draw, [rows, JSON.stringify(diag), useN]);
  const api_ = useRef(null);
  api_.current = {
    hit: (px) => (state.wf.status[phase] !== 'locked' && geo.current && Math.abs(geo.current.px - px) < 8 ? { id: 1, cursor: 'ew-resize' } : null),
    move: (_, px) => setParam(phase, 'use_pcs', Math.max(1, Math.min(nPcs, Math.round(geo.current.x.inv(px))))),
    end: () => flush(),
  };
  useLineDrag(ref, api_);
  return html`<section class="plotbox"><header><b>Scree</b>
    <span class="muted"> filled points: JackStraw p ${'<'} ${alpha}; dashed lines: suggestions of select_pcs; drag the solid line to choose how many PCs the graph uses</span></header>
    <canvas ref=${ref} class="plot tall" role="img" aria-label="scree plot of principal components"></canvas></section>`;
}

export function FeaturesScreen({ phase }) {
  const wf = state.wf;
  const has = !!wf.runs[phase];
  const scree = useData(() => (has ? api.data(phase, 'scree') : null), [has, state.dataVersion]);
  const dec = { data: wf.tool_decisions[phase] };
  if (!has) return html`<${Empty}><h3>Run features to see the scree</h3><p>Normalisation, highly variable genes and PCA. Set <code>select_pcs</code> to get elbow / asymptote / JackStraw suggestions.</p></${Empty}>`;
  if (scree.err) return html`<div class="note note-error">${scree.err}</div>`;
  if (!scree.data) return html`<${Empty}>Loading...</${Empty}>`;
  const diag = dec.data ? dec.data.diagnostics : {};
  return html`<div><${Scree} phase=${phase} rows=${Array.isArray(scree.data) ? scree.data : scree.data.rows} diag=${diag} alpha=${wf.parameters[phase].jackstraw_alpha} />
    ${dec.data && html`<p class="muted">${dec.data.counts.cells_kept.toLocaleString()} of ${dec.data.counts.cells_in.toLocaleString()} cells, ${dec.data.counts.genes_kept.toLocaleString()} of ${dec.data.counts.genes_in.toLocaleString()} genes kept, ${dec.data.counts.hvg} highly variable.</p>`}</div>`;
}
