// Doublets screen: score histogram (observed vs simulated) with a draggable threshold.
import { html, useRef, useMemo } from '../vendor.js';
import { state } from '../store.js';
import { api } from '../api.js';
import { setParam, flush } from '../actions.js';
import { useData, Empty } from '../ui.js';
import { useCanvas, useLineDrag, drawAxes, drawLine, lin, labelTicks } from '../lib/chart.js';
import { niceTicks, fmt, roundTo } from '../lib/qcmath.js';

function Hist({ hist, thr, auto }) {
  const geo = useRef(null);
  const draw = (ctx, w, h, th) => {
    const box = { l: 52, r: w - 12, t: 14, b: h - 38 };
    const x = lin(0, 1, box.l, box.r);
    const ymax = Math.max(...hist.bins.map((b) => Math.max(b.observed, b.simulated))) * 1.08;
    const y = lin(0, ymax, box.b, box.t);
    drawAxes(ctx, box, { f: x, ticks: labelTicks(niceTicks(0, 1, 5)) }, { f: y, ticks: labelTicks(niceTicks(0, ymax, 4)) }, th, { xlabel: 'doublet score', ylabel: 'cells' });
    for (const [key, color, alpha] of [['simulated', th.removed, 0.55], ['observed', th.kept, 0.75]]) {
      ctx.globalAlpha = alpha; ctx.fillStyle = color;
      for (const b of hist.bins) ctx.fillRect(x(b.lo) + 0.5, y(b[key]), Math.max(1, x(b.hi) - x(b.lo) - 1), box.b - y(b[key]));
    }
    ctx.globalAlpha = 1;
    ctx.font = '12px system-ui'; ctx.textAlign = 'right'; ctx.textBaseline = 'alphabetic';
    ctx.fillStyle = th.kept; ctx.fillText('\u25A0 observed cells', box.r - 8, box.t + 14);
    ctx.fillStyle = th.removed; ctx.fillText('\u25A0 simulated doublets', box.r - 8, box.t + 30);
    drawLine(ctx, box, true, x(thr), th.fg, `threshold ${fmt(thr)}${auto ? ' (auto)' : ''}`, { align: 'right', active: true, dash: auto ? [5, 3] : [] });
    geo.current = { px: x(thr), x };
  };
  const ref = useCanvas(draw, [hist, thr, auto]);
  const api_ = useRef(null);
  api_.current = {
    hit: (px) => (state.wf.status.doublets !== 'locked' && geo.current && Math.abs(geo.current.px - px) < 8 ? { id: 1, cursor: 'ew-resize' } : null),
    move: (_, px) => setParam('doublets', 'threshold', String(roundTo(Math.max(0, Math.min(1, geo.current.x.inv(px))), 3))),
    end: () => flush(),
  };
  useLineDrag(ref, api_);
  return html`<canvas ref=${ref} class="plot tall" role="img" aria-label="doublet score histogram"></canvas>`;
}

export function DoubletsScreen() {
  const wf = state.wf;
  if (!wf.parameters.doublets.enabled) return html`<${Empty}><h3>Doublet removal is off</h3><p>It is optional and removes cells. Switch it on with the toggle in the phase list or the <code>enabled</code> parameter.</p></${Empty}>`;
  const has = !!wf.runs.doublets;
  const hist = useData(() => (has ? api.data('doublets', 'hist') : null), [has, state.dataVersion]);
  const scores = useData(() => (has ? api.columns('doublets', 'scores') : null), [has, state.dataVersion]);
  if (!has) return html`<${Empty}><h3>Run doublets to see the scores</h3></${Empty}>`;
  if (hist.err) return html`<div class="note note-error">${hist.err}</div>`;
  if (!hist.data) return html`<${Empty}>Loading...</${Empty}>`;
  const raw = wf.parameters.doublets.threshold;
  const resolved = wf.runs.doublets.resolved.threshold;
  const thr = Number.isFinite(Number(raw)) && raw !== '' ? Number(raw) : typeof resolved === 'number' ? resolved : hist.data.threshold ?? 0.5;
  let flagged = null;
  if (scores.data) { const s = scores.data.cols.score; flagged = 0; for (let i = 0; i < s.length; i++) if (s[i] >= thr) flagged++; }
  return html`<section class="plotbox"><header><b>Doublet scores</b>
    ${flagged !== null && html`<span class="counter-inline"> <b class="big removed">${flagged}</b> cells flagged at ${fmt(thr)} (${(100 * flagged / scores.data.n).toFixed(1)}%)</span>`}</header>
    <${Hist} hist=${hist.data} thr=${thr} auto=${raw === 'auto' || ['valley', 'expected', 'estimate'].includes(raw)} /></section>`;
}
