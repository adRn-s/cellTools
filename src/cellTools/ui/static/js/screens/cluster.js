// Cluster screen: the resolution sweep (criterion table) and clusters / stability vs resolution.
import { html } from '../vendor.js';
import { state } from '../store.js';
import { api } from '../api.js';
import { setParam, startJob } from '../actions.js';
import { sweepCount } from '../lib/apply.js';
import { useData, Empty, NumberInput } from '../ui.js';
import { useCanvas, drawAxes, drawLine, lin, labelTicks } from '../lib/chart.js';
import { niceTicks } from '../lib/qcmath.js';
import { CAT } from '../lib/palette.js';

const rnd = (v) => Math.round(v * 1000) / 1000;
const num = (v, d) => (typeof v === 'number' ? v.toFixed(d) : '\u2013');

function SweepPlot({ rows, chosen }) {
  const draw = (ctx, w, h, th) => {
    const box = { l: 52, r: w - 56, t: 14, b: h - 38 };
    const r0 = rnd(rows[0].resolution), r1 = rnd(rows[rows.length - 1].resolution);
    const x = lin(r0 - 0.05, r1 + 0.05, box.l, box.r);
    const cmax = Math.max(...rows.map((r) => r.clusters)) * 1.1;
    const yc = lin(0, cmax, box.b, box.t), ya = lin(0, 1, box.b, box.t);
    drawAxes(ctx, box, { f: x, ticks: labelTicks(niceTicks(r0, r1, 8)) }, { f: yc, ticks: labelTicks(niceTicks(0, cmax, 5)) }, th, { xlabel: 'Leiden resolution', ylabel: 'clusters' });
    ctx.font = '11px system-ui'; ctx.fillStyle = th.muted; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
    for (const t of [0, 0.25, 0.5, 0.75, 1]) ctx.fillText(t.toFixed(2), box.r + 6, ya(t));
    ctx.save(); ctx.translate(w - 8, (box.t + box.b) / 2); ctx.rotate(Math.PI / 2); ctx.textAlign = 'center'; ctx.textBaseline = 'top'; ctx.fillStyle = th.fg; ctx.fillText('stability (mean pairwise ARI)', 0, 0); ctx.restore();
    // ARI 0.9: the rule of `auto`
    ctx.save(); ctx.strokeStyle = CAT[1]; ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(box.l, ya(0.9)); ctx.lineTo(box.r, ya(0.9)); ctx.stroke(); ctx.restore();
    ctx.fillStyle = CAT[1]; ctx.textAlign = 'right'; ctx.textBaseline = 'bottom'; ctx.fillText('auto picks the finest resolution above this (ARI 0.9)', box.r - 6, ya(0.9) - 3);
    const series = (key, f, color, shape) => {
      const pts = rows.filter((r) => typeof r[key] === 'number');   // stability is null without restarts
      ctx.strokeStyle = color; ctx.fillStyle = color; ctx.lineWidth = 2; ctx.beginPath();
      pts.forEach((r, i) => (i ? ctx.lineTo(x(r.resolution), f(r[key])) : ctx.moveTo(x(r.resolution), f(r[key])))); ctx.stroke();
      pts.forEach((r) => { const px = x(r.resolution), py = f(r[key]); ctx.beginPath(); if (shape === 'circle') ctx.arc(px, py, 4, 0, 7); else ctx.rect(px - 4, py - 4, 8, 8); ctx.fill(); });
    };
    series('clusters', yc, CAT[0], 'circle');
    series('mean_pairwise_ari', ya, CAT[5], 'square');
    if (typeof chosen === 'number') drawLine(ctx, box, true, x(chosen), th.fg, `resolution ${chosen}`, { align: 'right' });
  };
  const ref = useCanvas(draw, [rows, chosen]);
  return html`<canvas ref=${ref} class="plot tall" role="img" aria-label="clusters and stability against resolution"></canvas>`;
}

export function ClusterScreen() {
  const wf = state.wf;
  const sweep = useData(() => api.data('cluster', 'sweep'), [!!wf.runs.cluster, state.dataVersion]);
  const locked = wf.status.cluster === 'locked';
  const res = wf.parameters.cluster.resolution;
  const chosen = typeof res === 'number' ? res : wf.runs.cluster ? wf.runs.cluster.resolved.resolution : undefined;
  const busy = state.job && state.job.state === 'running';
  const ex = wf.explore.cluster;
  const est = { n: sweepCount(ex.resolution_min, ex.resolution_max, ex.resolution_step) };
  const hasAri = !!(sweep.data && sweep.data.some((r) => typeof r.mean_pairwise_ari === 'number'));
  return html`<div>
    <section class="plotbox"><header><b>Explore resolutions</b> <span class="muted">a diagnostic sweep; it never changes the analysis</span></header>
      <div class="explore-box">
        ${[['resolution_min', 'from', false], ['resolution_max', 'to', false], ['resolution_step', 'step', false], ['seeds', 'seeds per resolution', true]].map(([k, t, int]) => html`<label>${t}
          <${NumberInput} value=${ex[k]} integer=${int} disabled=${busy} onChange=${(v) => v !== null && setParam('explore', k, v)} /></label>`)}
        <button type="button" class="primary" disabled=${busy || est.n < 1} onClick=${() => startJob('cluster', 'explore')}>${wf.cache.hit.explore ? 'Load cached sweep' : 'Explore resolutions'}</button>
      </div>
      <p class="muted" style="margin:8px 0 0">${est.n} resolutions x ${ex.seeds} seeds = ${est.n * ex.seeds} Leiden runs.
        ${' '}${ex.seeds >= 2 ? 'Stability (mean pairwise ARI between the seeds) is computed per resolution.' : 'With fewer than 2 seeds there is no stability: set 2 or more.'}</p></section>
    ${sweep.err ? html`<${Empty}><p>${sweep.err}</p><p>Run the cluster phase, or press Explore resolutions for the diagnostic sweep.</p></${Empty}>` : !sweep.data ? html`<${Empty}>Loading...</${Empty}>` : html`
      <section class="plotbox"><header><b>Clusters and stability vs resolution</b>
        <span><span style=${'color:' + CAT[0]}>\u25CF</span> clusters (left axis)</span> ${hasAri ? html`<span><span style=${'color:' + CAT[5]}>\u25A0</span> stability, mean pairwise ARI (right axis)</span>` : html`<span class="muted">no stability yet: explore with 2 or more seeds</span>`}</header><${SweepPlot} rows=${sweep.data} chosen=${chosen} /></section>
      <section class="plotbox"><header><b>Criterion table</b> <span class="muted">stability is a diagnostic, not a recommendation</span></header>
        <table class="grid"><thead><tr><th>resolution</th><th>clusters</th><th title="mean pairwise ARI between the seeds">mean ARI</th><th title="minimum pairwise ARI">min ARI</th><th>modularity</th><th></th></tr></thead>
        <tbody>${sweep.data.map((r) => html`<tr class=${Math.abs(r.resolution - chosen) < 1e-6 || r.chosen ? 'sel' : ''}><td>${rnd(r.resolution)}${r.chosen ? ' (auto)' : ''}</td><td>${Number.isInteger(r.clusters) ? r.clusters : r.clusters.toFixed(1)}</td>
          <td>${num(r.mean_pairwise_ari, 2)}${r.mean_pairwise_ari >= 0.9 ? ' ✓' : ''}</td><td>${num(r.min_pairwise_ari, 2)}</td><td>${num(r.modularity, 3)}</td>
          <td><button type="button" class="small" disabled=${locked} onClick=${() => setParam('cluster', 'resolution', rnd(r.resolution), { immediate: true })}>use</button></td></tr>`)}</tbody></table>
      </section>`}
  </div>`;
}
