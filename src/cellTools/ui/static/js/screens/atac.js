// ATAC screens: the counts run, QC distributions with the resolved gates, the spectral scree and the cluster facts.
import { html, useRef, useMemo } from '../vendor.js';
import { state } from '../store.js';
import { api } from '../api.js';
import { useData, Empty } from '../ui.js';
import { useCanvas, drawAxes, drawLine, lin, labelTicks } from '../lib/chart.js';
import { niceTicks, fmt, makeTransform, extent, histogram } from '../lib/qcmath.js';
import { CAT } from '../lib/palette.js';

const BINS = 60;

// Bars over [lo, hi] in transformed space (tf); lines mark resolved thresholds {v, text}.
function BarPlot({ title, what, counts, lo, hi, tf, lines = [] }) {
  const draw = (ctx, w, h, th) => {
    const box = { l: 52, r: w - 12, t: 14, b: h - 38 };
    const x = lin(lo, hi, box.l, box.r);
    const ymax = Math.max(1, ...counts) * 1.08;
    const y = lin(0, ymax, box.b, box.t);
    drawAxes(ctx, box, { f: x, ticks: labelTicks(niceTicks(lo, hi, 6), (v) => fmt(tf.inv(v))) },
      { f: y, ticks: labelTicks(niceTicks(0, ymax, 4)) }, th, { xlabel: title, ylabel: 'cells' });
    const bw = (hi - lo) / counts.length;
    ctx.fillStyle = CAT[0];
    counts.forEach((c, i) => {
      if (c) ctx.fillRect(x(lo + i * bw), y(c), Math.max(1, x(lo + (i + 1) * bw) - x(lo + i * bw) - 1), box.b - y(c));
    });
    lines.forEach((L, j) => drawLine(ctx, box, true, x(tf.fwd(L.v)), th.removed, L.text, { align: 'left', row: j, dash: [5, 3] }));
  };
  const ref = useCanvas(draw, [counts, lo, hi, JSON.stringify(lines)]);
  return html`<section class="plotbox"><header><b>${title}</b> <span class="muted">${what}</span></header>
    <canvas ref=${ref} class="plot" role="img" aria-label=${title + ' distribution'}></canvas></section>`;
}

// cellQC-atac metrics: fragments are binned on a log axis, the rest linear. Gate: resolved key of the threshold line.
const QC_PLOTS = [
  { col: 'n_fragments', title: 'fragments per cell', log: true, gate: 'min_fragments' },
  { col: 'TSS_enrichment', title: 'TSS enrichment', gate: 'min_tsse' },
  { col: 'FRiP', title: 'FRiP', what: 'fraction of fragments in peaks' },
  { col: 'nucleosome_ratio', title: 'nucleosome ratio' },
];

const histOf = (a, log) => {
  const tf = makeTransform(!!log);
  const [lo, hi] = extent(a, tf);
  return { counts: histogram(a, tf, lo, hi, BINS), lo, hi, tf };
};

export function AtacCountsScreen({ phase }) {
  const wf = state.wf;
  const p = wf.parameters[phase] || {};
  if (!wf.runs[phase]) return html`<${Empty}><h3>Run counts</h3><p>Counts the fragments over the peaks, per barcode. Set the peaks, chrom sizes and barcodes files in the form, then run. In a multiome workflow an ATAC store (or an .h5mu input) is imported instead of counting, and the run checks the barcode overlap with the RNA. The run writes the peak-by-cell store and no decisions.json.</p></${Empty}>`;
  return html`<section class="plotbox"><header><b>Counts</b></header>
    <dl class="facts"><dt>peaks</dt><dd>${p.peaks || '-'}</dd><dt>chrom sizes</dt><dd>${p.chrom_sizes || '-'}</dd>
      <dt>barcodes</dt><dd>${p.barcodes || '-'}</dd></dl></section>`;
}

export function AtacQcScreen({ phase }) {
  const wf = state.wf;
  const has = !!wf.runs[phase];
  const m = useData(() => (has ? api.columns(phase, 'metrics') : null), [has, state.dataVersion]);
  const dec = wf.tool_decisions[phase];
  const cols = m.data && m.data.cols;
  const frag = dec && dec.diagnostics ? dec.diagnostics.fragment_length_hist : null;
  const plots = useMemo(() => (cols ? QC_PLOTS.filter((P) => cols[P.col]).map((P) => ({ ...P, ...histOf(cols[P.col], P.log) })) : []), [cols]);
  const fl = useMemo(() => (frag ? { counts: frag, lo: 0, hi: frag.length * 10, tf: makeTransform(false) } : null), [frag]);
  if (!has) return html`<${Empty}><h3>Run QC to see the distributions</h3><p>cellQC-atac marks the cells that fail the fragment and TSS gates. The run removes nothing.</p></${Empty}>`;
  if (m.err) return html`<div class="note note-error">${m.err}</div>`;
  if (!cols) return html`<${Empty}>Loading...</${Empty}>`;
  const n = cols.pass_qc.length;
  const pass = cols.pass_qc.reduce((s, v) => s + v, 0);
  const res = (dec && dec.resolved) || {};
  return html`<div>
    <p class="muted">${pass.toLocaleString()} of ${n.toLocaleString()} cells pass QC; ${(n - pass).toLocaleString()} are flagged. Lines: resolved gates of cellQC-atac.</p>
    ${plots.map((P) => html`<${BarPlot} key=${P.col} title=${P.title} what=${P.what || ''} counts=${P.counts} lo=${P.lo} hi=${P.hi} tf=${P.tf}
      lines=${P.gate && res[P.gate] !== undefined ? [{ v: res[P.gate], text: `${P.gate} ${fmt(res[P.gate])}` }] : []} />`)}
    ${fl && html`<${BarPlot} title="fragment length" what="bp, 10 bp bins; last bin holds 1000 bp and up" counts=${fl.counts} lo=${fl.lo} hi=${fl.hi} tf=${fl.tf} />`}
  </div>`;
}

export function AtacFeaturesScreen({ phase }) {
  const wf = state.wf;
  const dec = wf.tool_decisions[phase];
  if (!wf.runs[phase]) return html`<${Empty}><h3>Run features to see the scree</h3><p>Spectral embedding of the peaks of the cells that pass QC. The scree shows the eigenvalue of each component; the first n_components are kept.</p></${Empty}>`;
  if (!dec) return html`<${Empty}>The features run wrote no decisions.json.</${Empty}>`;
  return html`<div><${Scree} eig=${dec.diagnostics.eigenvalues} kept=${dec.counts.n_components} />
    <p class="muted">${dec.counts.n_cells_pass.toLocaleString()} cells, ${dec.resolved.n_features.toLocaleString()} peaks, ${dec.counts.n_components} components kept.</p></div>`;
}

function Scree({ eig, kept }) {
  const draw = (ctx, w, h, th) => {
    const box = { l: 52, r: w - 12, t: 14, b: h - 38 };
    const n = eig.length;
    const x = lin(0.5, n + 0.5, box.l, box.r);
    const ymax = Math.max(...eig) * 1.08;
    const y = lin(0, ymax, box.b, box.t);
    drawAxes(ctx, box, { f: x, ticks: labelTicks(niceTicks(1, n, 10)) },
      { f: y, ticks: labelTicks(niceTicks(0, ymax, 5)) }, th, { xlabel: 'spectral component', ylabel: 'eigenvalue' });
    ctx.strokeStyle = th.fg; ctx.lineWidth = 1.5; ctx.beginPath();
    eig.forEach((v, i) => (i ? ctx.lineTo(x(i + 1), y(v)) : ctx.moveTo(x(i + 1), y(v)))); ctx.stroke();
    eig.forEach((v, i) => { ctx.beginPath(); ctx.arc(x(i + 1), y(v), 3.5, 0, 7); ctx.fillStyle = i < kept ? th.kept : th.bg; ctx.fill(); ctx.strokeStyle = th.kept; ctx.stroke(); });
    drawLine(ctx, box, true, x(kept + 0.5), th.fg, `kept ${kept}`, { dash: [6, 3], align: 'left', active: true });
  };
  const ref = useCanvas(draw, [eig, kept]);
  return html`<section class="plotbox"><header><b>Scree</b>
    <span class="muted"> filled points: kept components; the dashed line marks the last one kept</span></header>
    <canvas ref=${ref} class="plot tall" role="img" aria-label="scree plot of spectral eigenvalues"></canvas></section>`;
}

export function ClusterFactsScreen({ phase }) {
  const wf = state.wf;
  const dec = wf.tool_decisions[phase];
  if (!wf.runs[phase]) return html`<${Empty}><h3>Run cluster</h3><p>Leiden clustering of the graph. The resolution is set in the form; there is no resolution sweep for ATAC.</p></${Empty}>`;
  if (!dec) return html`<${Empty}>The cluster run wrote no decisions.json.</${Empty}>`;
  const d = dec.diagnostics;
  return html`<section class="plotbox"><header><b>Cluster</b></header>
    <dl class="facts"><dt>cells</dt><dd>${dec.counts.cells.toLocaleString()}</dd><dt>clusters</dt><dd>${dec.counts.clusters}</dd>
      <dt>resolution</dt><dd>${d.resolution}</dd><dt>modularity</dt><dd>${fmt(d.modularity)}</dd></dl></section>`;
}
