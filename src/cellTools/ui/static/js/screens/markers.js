import { html, useState, useEffect, useRef } from '../vendor.js';
import { state, blockRun, update } from '../store.js';
import { api } from '../api.js';
import { setParam } from '../actions.js';
import { useData, Empty, Segmented, NumberInput, Chip } from '../ui.js';
import { useCanvas, lin, drawAxes, drawLine, labelTicks } from '../lib/chart.js';
import { niceTicks } from '../lib/qcmath.js';
import * as M from '../lib/markers.js';

const SIG_UP = '#0072B2', SIG_DOWN = '#D55E00';   // colour-blind safe pair; the table is the text alternative
const COLS = ['gene', 'n_a', 'n_b', 'pct_a', 'pct_b', 'mean_a', 'mean_b', 'log2fc', 'z', 'p', 'p_adj', 'score'];
const VIEW0 = { contrast: '', offset: 0, limit: 100, sort: 'score', order: 'desc', q: '', direction: 'both',
  minAbsLog2fc: 0, maxPAdj: 1, minPct: 0, testedOnly: false };

export function MarkersScreen() {
  const wf = state.wf;
  const ran = !!(wf.runs && wf.runs.markers);
  const tool = (wf.tool_decisions && wf.tool_decisions.markers) || {};
  const diag = tool.diagnostics || {};
  const contrasts = (wf.parameters.markers && wf.parameters.markers.contrasts) || [];
  // The table filters, and the gene picked on the volcano, are shared: a volcano click filters the table.
  const [view, setView] = useState(VIEW0);
  const [sel, setSel] = useState(null);

  const params = wf.parameters.markers || {};
  const groupby = params.groupby || 'leiden';
  const meta = params.metadata || null;
  const locked = wf.status.markers === 'locked';
  const [nonce, setNonce] = useState(0);
  const groups = useData(() => api.markersGroups(groupby), [ran, state.dataVersion, groupby, meta, nonce]);
  const ids = groups.data ? groups.data.groups.map((g) => g.id) : null;
  const list = M.effectiveContrasts(contrasts, ids || []);
  const status = ids ? list.map((c) => M.contrastStatus(c, ids)) : [];
  const blockMsg = ids && status.some((s) => !s.ok)
    ? 'Run is disabled: a contrast names a cluster that does not exist, or has an empty side. Fix it in Contrasts.'
    : null;
  useEffect(() => {
    blockRun('markers', blockMsg);
    return () => blockRun('markers', null);
  }, [blockMsg]);

  const setContrasts = (next) => setParam('markers', 'contrasts', next, { immediate: true });

  return html`
    <${ContrastsBox} list=${list} status=${status} groups=${groups} groupby=${groupby} meta=${meta}
      stamp=${`${meta}|${nonce}`} locked=${locked} reload=${() => setNonce((n) => n + 1)}
      setContrasts=${setContrasts} explicit=${contrasts.length > 0} blockMsg=${blockMsg} />
    <${TableBox} ran=${ran} list=${list} diag=${diag} view=${view} setView=${setView} sel=${sel} />
    <${VolcanoBox} ran=${ran} diag=${diag} view=${view} setView=${setView} sel=${sel} setSel=${setSel} />
    <${DotBox} ran=${ran} />
    <${DecisionsBox} ran=${ran} tool=${tool} diag=${diag} />
  `;
}

// ---- contrasts ------------------------------------------------------------------------------

// Usable columns are the choices; the others stay listed, disabled, with the reason as title.
const ColumnOptions = ({ columns }) => columns.map((c) => html`<option value=${c.name} disabled=${!c.usable}
  title=${c.usable ? '' : c.reason}>${c.name} (${c.n_distinct} values)${c.usable ? '' : ': not usable'}</option>`);

// Metadata path with its Check button, the groupby choice, and the groups of that column.
function GroupsPart({ d, groupby, meta, locked, reload }) {
  const [draft, setDraft] = useState(meta || '');
  const [err, setErr] = useState('');
  const [busy, setBusy] = useState(false);
  useEffect(() => setDraft(meta || ''), [meta]);
  const check = async () => {
    setBusy(true);
    try {
      update({ wf: await api.setParams('markers', { metadata: draft.trim() || null }) });
      setErr('');
      reload();
    } catch (e) {
      setErr(e.message);
    }
    setBusy(false);
  };
  return html`
    <div class="filters">
      <label class="wide">metadata file (TSV, barcode first; one column per group)
        <input type="text" id="mk-meta" value=${draft} disabled=${locked || busy} placeholder="none: store columns only"
          onInput=${(e) => setDraft(e.currentTarget.value)} /></label>
      <button type="button" disabled=${locked || busy} onClick=${check}>Check</button>
    </div>
    ${err ? html`<p class="note note-error" role="alert">${err}</p>` : null}
    <label>groupby
      <select id="mk-groupby" disabled=${locked} onChange=${(e) => setParam('markers', 'groupby', e.currentTarget.value, { immediate: true })}>
        <${ColumnOptions} columns=${d.columns} />
      </select></label>
    ${d.metadata ? html`<p class="muted">${d.metadata.rows} rows in the file, ${d.metadata.extra_rows} not in the store (ignored)</p>` : null}
    ${d.warnings.map((w) => html`<p class="note note-warn">${w}</p>`)}
    <ul class="chips" aria-label=${`groups of ${groupby}`}>
      ${d.groups.map((g) => html`<li><${Chip} kind="run">${g.id} · ${g.n} cells<//></li>`)}
    </ul>`;
}

function ContrastsBox({ list, status, groups, groupby, meta, stamp, locked, reload, setContrasts, explicit, blockMsg }) {
  const replace = (i) => (next) => setContrasts(list.map((c, j) => (j === i ? next : c)));
  const d = groups.data;
  const ids = d ? d.groups.map((g) => g.id) : null;
  return html`
    <section class="plotbox contrasts" aria-labelledby="mk-contrasts-h">
      <header><b id="mk-contrasts-h">Groups and contrasts</b>
        <span class="muted"> a cluster cannot be on both sides; side b is rest or a set of clusters</span></header>
      ${groups.err
        ? html`<${Empty}>No cluster store: run cluster first. (${groups.err})<//>`
        : !d ? html`<p class="muted" role="status">Loading clusters…</p>` : html`<${GroupsPart} d=${d} groupby=${groupby}
            meta=${meta} locked=${locked} reload=${reload} />`}
      ${ids ? html`
        <div class="row-actions">
          <button type="button" aria-pressed=${!explicit} disabled=${locked} onClick=${() => setContrasts([])}>every cluster vs rest</button>
          <button type="button" disabled=${locked} onClick=${() => setContrasts([...list, M.newContrast(ids)])}>add contrast</button>
        </div>` : null}
      ${blockMsg ? html`<p class="note note-error" role="alert">${blockMsg}</p>` : null}
      ${ids && list.map((c, i) => html`<${ContrastRow} key=${i} i=${i} c=${c} st=${status[i]} ids=${ids}
        columns=${d.columns} stamp=${stamp} compact=${!explicit} locked=${locked}
        onChange=${replace(i)} onRemove=${() => setContrasts(list.filter((_, j) => j !== i))} />`)}
    </section>`;
}

// The values of the "Only inside" column as checkboxes. A stale id stays visible with a remove button.
function WithinIds({ c, stamp, locked, onChange }) {
  const w = c.within;
  const groups = useData(() => api.markersGroups(w.column), [w.column, stamp, state.dataVersion]);
  if (groups.err) return html`<${Empty}>${groups.err}<//>`;
  if (!groups.data) return html`<p class="muted" role="status">Loading ${w.column} values…</p>`;
  const have = groups.data.groups.map((g) => g.id);
  return html`
    <div class="cset-ids" role="group" aria-label=${`ids of ${w.column}`}>
      ${groups.data.groups.map((g) => html`<label class="cbx"><input type="checkbox" checked=${w.ids.includes(g.id)}
        disabled=${locked} onChange=${() => onChange(M.toggleWithinId(c, g.id))} /> ${g.id} <span class="muted">(${g.n})</span></label>`)}
      ${w.ids.filter((id) => !have.includes(id)).map((id) => html`<span class="stale"><${Chip} kind="error">no such id: ${id}<//>
        <button type="button" class="linkbtn" disabled=${locked} onClick=${() => onChange(M.toggleWithinId(c, id))}>remove ${id}</button></span>`)}
    </div>`;
}

function ContrastRow({ i, c, st, ids, columns, stamp, compact, locked, onChange, onRemove }) {
  const [open, setOpen] = useState(!compact || (!c.a.length && !c.within));
  const rest = M.isRest(c.b);
  const label = M.contrastLabel(c);
  const sideIds = (side) => (side === 'a' ? c.a : rest ? [] : c.b);
  const sideBox = (side, title) => html`
    <fieldset class="cset">
      <legend>${title}</legend>
      ${side === 'b' ? html`
        <label class="cbx"><input type="checkbox" checked=${rest} disabled=${locked} onChange=${() => onChange(M.setBRest(c, !rest))} />
          rest (every other cluster)</label>` : null}
      ${ids.map((id) => html`
        <label class="cbx"><input type="checkbox" checked=${sideIds(side).includes(id)} disabled=${locked || (side === 'b' && rest)}
          onChange=${() => onChange(M.toggleMember(c, side, id))} /> ${id}</label>`)}
      ${st.missing.filter((id) => sideIds(side).includes(id)).map((id) => html`
        <span class="stale">
          <${Chip} kind="error">no such cluster: ${id}<//>
          <button type="button" class="linkbtn" disabled=${locked} onClick=${() => onChange(M.toggleMember(c, side, id))}>remove ${id}</button>
        </span>`)}
    </fieldset>`;
  const within = html`
    <fieldset class="cset within">
      <legend>Only inside</legend>
      <label>column
        <select disabled=${locked} value=${c.within ? c.within.column : ''}
          onChange=${(e) => onChange(M.setWithinColumn(c, e.currentTarget.value || null))}>
          <option value="">(all cells)</option>
          <${ColumnOptions} columns=${columns} />
        </select></label>
      ${c.within ? html`<${WithinIds} c=${c} stamp=${stamp} locked=${locked} onChange=${onChange} />` : null}
    </fieldset>`;
  return html`
    <div class=${'contrast' + (st.ok ? '' : ' bad') + (compact ? ' compact' : '')} role="group" aria-label=${`contrast ${i + 1}`}>
      <div class="ctitle">
        ${compact
          ? html`<button type="button" class="linkbtn" aria-expanded=${open} onClick=${() => setOpen(!open)}>${i + 1}. ${label}</button>`
          : html`<b>${i + 1}. ${label}</b>`}
        <button type="button" class="linkbtn" disabled=${locked} onClick=${onRemove}>remove contrast ${i + 1}</button>
      </div>
      ${open ? html`<div class="sets">${sideBox('a', 'side a')}${sideBox('b', 'side b')}${within}</div>` : null}
      ${st.error ? html`<p class="note note-error">${st.error}</p>` : null}
    </div>`;
}

// ---- table ----------------------------------------------------------------------------------

function TableBox({ ran, list, diag, view, setView, sel }) {
  const query = M.tableQuery(view);
  const table = useData(() => (ran ? api.markersTable(query) : Promise.resolve(null)),
    [query, ran, state.dataVersion]);
  const d = table.data;
  const method = d ? d.p_adjust : diag.p_adjust;
  const cur = d ? d.contrast : view.contrast;
  // Any filter change goes back to the first page.
  const set = (patch) => setView({ ...view, offset: 0, ...patch });
  const sortTo = (key) => setView({ ...view, ...M.nextSort(view, key), offset: 0 });
  const page = (offset) => setView({ ...view, offset });
  useEffect(() => {
    const el = document.getElementById('mk-sel');
    if (el) el.scrollIntoView({ block: 'nearest' });
  }, [sel, d]);

  return html`
    <section class="plotbox" aria-labelledby="mk-table-h">
      <header><b id="mk-table-h">Markers table</b>
        ${d ? html`<span class="muted"> ${d.total} rows · p_adj method: ${method}</span>` : null}</header>
      ${d ? html`<p class="caveat" role="note"><b>p-value caveat:</b> ${M.pCaveat(runTest(diag))}</p>` : null}
      <div class="filters">
        <label>contrast
          <select value=${cur} disabled=${!d} onChange=${(e) => set({ contrast: e.currentTarget.value })}>
            ${(d ? d.contrasts : list.map(M.contrastLabel)).map((c) => html`<option value=${c}>${c}</option>`)}
          </select></label>
        <label>gene <input type="search" value=${view.q} placeholder="gene name or id"
          onInput=${(e) => set({ q: e.currentTarget.value })} /></label>
        <div>
          <${Segmented} label="direction" value=${view.direction} onChange=${(v) => set({ direction: v })}
            options=${[['both', 'both'], ['up', 'up'], ['down', 'down']]} />
        </div>
        <label>min |log2 fold-change|
          <${NumberInput} value=${view.minAbsLog2fc} onChange=${(v) => set({ minAbsLog2fc: v ?? 0 })} /></label>
        <label>max p_adj
          <select value=${String(view.maxPAdj)} onChange=${(e) => set({ maxPAdj: Number(e.currentTarget.value) })}>
            <option value="1">any</option><option value="0.05">0.05</option>
            <option value="0.01">0.01</option><option value="0.001">0.001</option>
          </select></label>
        <label>min detection fraction
          <${NumberInput} value=${view.minPct} onChange=${(v) => set({ minPct: v ?? 0 })} /></label>
        <label class="cbx"><input type="checkbox" checked=${view.testedOnly}
          onChange=${(e) => set({ testedOnly: e.currentTarget.checked })} /> tested only</label>
      </div>
      <div class="row-actions">
        <a class="btn" href=${api.exportMarkersUrl('tsv')} download>Export run TSV</a>
        <a class="btn" href=${api.exportMarkersUrl('csv')} download>Export run CSV</a>
        ${cur ? html`
          <a class="btn" href=${api.exportMarkersUrl('tsv', cur)} download>Export ${cur} TSV</a>
          <a class="btn" href=${api.exportMarkersUrl('csv', cur)} download>Export ${cur} CSV</a>` : null}
      </div>
      ${!ran ? html`<${Empty}>No markers table yet: run markers first.<//>`
        : table.err ? html`<${Empty}>${table.err}<//>`
        : !d ? html`<p class="muted" role="status">Loading table…</p>`
        : html`
          <div class="tbl-wrap">
            <table class="grid">
              <thead><tr>
                ${COLS.map((key) => {
                  const on = view.sort === key;
                  const label = key === 'p_adj' ? M.pAdjHeader(method) : key;
                  return html`<th scope="col" aria-sort=${on ? (view.order === 'asc' ? 'ascending' : 'descending') : 'none'}>
                    <button type="button" class="sortbtn" onClick=${() => sortTo(key)}>${label}${on ? (view.order === 'asc' ? ' ▲' : ' ▼') : ''}</button></th>`;
                })}
                <th scope="col">tested</th>
                <th scope="col">within</th>
              </tr></thead>
              <tbody>
                ${d.rows.length === 0
                  ? html`<tr><td colspan="14" class="muted">No gene passes these filters.</td></tr>`
                  : d.rows.map((r) => html`
                    <tr id=${r.gene === sel ? 'mk-sel' : null} class=${r.gene === sel ? 'sel' : ''}>
                      <td>${r.gene}</td>
                      <td>${r.n_a}</td><td>${r.n_b}</td>
                      <td>${M.fmtNum(r.pct_a, 2)}</td><td>${M.fmtNum(r.pct_b, 2)}</td>
                      <td>${M.fmtNum(r.mean_a, 3)}</td><td>${M.fmtNum(r.mean_b, 3)}</td>
                      <td>${M.fmtNum(r.log2fc, 2)}</td><td>${M.fmtNum(r.z, 2)}</td>
                      <td>${M.fmtP(r.p)}</td><td>${M.fmtP(r.p_adj)}</td><td>${M.fmtNum(r.score, 3)}</td>
                      <td>${r.tested ? 'yes' : 'no'}</td>
                      <td>${r.within || html`<span class="muted">all cells</span>`}</td>
                    </tr>`)}
              </tbody>
            </table>
          </div>
          <div class="row-actions pager">
            <button type="button" disabled=${view.offset === 0} onClick=${() => page(Math.max(0, view.offset - view.limit))}>previous</button>
            <span>${d.total ? `rows ${view.offset + 1} to ${Math.min(view.offset + view.limit, d.total)} of ${d.total}` : '0 rows'}</span>
            <button type="button" disabled=${view.offset + view.limit >= d.total} onClick=${() => page(view.offset + view.limit)}>next</button>
          </div>`}
    </section>`;
}

// ---- volcano --------------------------------------------------------------------------------

function VolcanoBox({ ran, diag, view, setView, sel, setSel }) {
  const data = useData(() => (ran ? api.markersVolcano(view.contrast) : Promise.resolve(null)),
    [ran, view.contrast, state.dataVersion]);
  const geo = useRef(null);
  const d = data.data;
  const onClick = (e) => {
    const g = geo.current;
    if (!g) return;
    const i = M.nearestIndex(g.px, g.py, e.offsetX, e.offsetY, 8);
    if (i < 0) return;
    setSel(d.gene[i]);
    setView({ ...view, q: d.gene[i], offset: 0 });
  };
  return html`
    <section class="plotbox" aria-labelledby="mk-volcano-h">
      <header><b id="mk-volcano-h">Volcano: p_adj (${d ? (d.p_adjust === 'holm' ? 'Holm' : 'BH') : '…'})</b>
        ${d ? html`<span class="muted"> ${d.contrast} · ${d.n} genes</span>` : null}</header>
      ${!ran ? html`<${Empty}>No volcano yet: run markers first.<//>`
        : data.err ? html`<${Empty}>${data.err}<//>`
        : !d ? html`<p class="muted" role="status">Loading volcano…</p>`
        : html`
          <${VolcanoCanvas} d=${d} diag=${diag} geo=${geo} onClick=${onClick} />
          <p class="hint">Blue: significant up (p_adj below 0.05). Orange: significant down. Grey: tested, not significant.
            Faded on the baseline: not tested. Dashed lines: ${diag.only_pos === false ? 'min_logfc on both sides' : 'min_logfc on the up side (only_pos is on)'} and p_adj 0.05.
            Click a point to filter the table to that gene.${sel ? ` Selected: ${sel}.` : ''}</p>`}
    </section>`;
}

function VolcanoCanvas({ d, diag, geo, onClick }) {
  const ref = useCanvas((ctx, w, h, th) => drawVolcano(ctx, w, h, th, d, diag, geo), [d, diag]);
  return html`<canvas ref=${ref} class="plot tall" role="img" onClick=${onClick}
    aria-label=${`Volcano plot of ${d.contrast}: log2 fold-change against -log10 p_adj for ${d.n} genes. The table has the same values.`}></canvas>`;
}

function drawVolcano(ctx, w, h, th, d, diag, geo) {
  const box = { l: 56, r: w - 12, t: 10, b: h - 42 };
  const dom = M.volcanoDomain(d.log2fc, d.neglog10_p_adj, d.min_logfc);
  const fx = lin(dom.x0, dom.x1, box.l, box.r), fy = lin(dom.y0, dom.y1, box.b, box.t);
  drawAxes(ctx, box, { f: fx, ticks: labelTicks(niceTicks(dom.x0, dom.x1, 5)) },
    { f: fy, ticks: labelTicks(niceTicks(0, dom.y1, 4)) }, th, { xlabel: 'log2 fold-change', ylabel: '-log10 p_adj' });
  const px = [], py = [];
  for (let i = 0; i < d.n; i++) {
    const x = d.log2fc[i];
    if (x === null) continue;
    const tested = d.tested[i];
    const sig = tested && d.neglog10_p_adj[i] > M.SIG_LINE;
    const y = tested ? fy(d.neglog10_p_adj[i]) : fy(0);
    const xp = fx(x);
    ctx.globalAlpha = tested ? (sig ? 1 : 0.6) : 0.35;
    ctx.fillStyle = sig ? (x > 0 ? SIG_UP : SIG_DOWN) : th.muted;
    ctx.beginPath(); ctx.arc(xp, y, tested ? 2.6 : 2, 0, 2 * Math.PI); ctx.fill();
    px.push(xp); py.push(y);
  }
  ctx.globalAlpha = 1;
  geo.current = { px, py };
  const onlyPos = diag.only_pos !== false;
  for (const x of M.volcanoLines(d.min_logfc, onlyPos).x) drawLine(ctx, box, true, fx(x), th.fg, '', { dash: [4, 3], grip: false });
  drawLine(ctx, box, false, fy(M.SIG_LINE), th.fg, 'p_adj 0.05', { dash: [4, 3], grip: false });
}

// ---- dot plot -------------------------------------------------------------------------------

function DotBox({ ran }) {
  const [top, setTop] = useState(M.TOP_DEFAULT);
  const n_ = M.clampTop(top);
  const data = useData(() => (ran ? api.markersDotplot(n_) : Promise.resolve(null)), [ran, n_, state.dataVersion]);
  const d = data.data;
  const n = d ? d.genes.length : 0;
  return html`
    <section class="plotbox" aria-labelledby="mk-dot-h">
      <header><b id="mk-dot-h">Dot plot: top genes per group</b>
        <label class="inline">top <${NumberInput} id="mk-top" value=${n_} integer=${true} onChange=${(v) => setTop(M.clampTop(v))} /></label>
        <span class="muted"> genes per contrast, 1 to 20</span></header>
      ${!ran ? html`<${Empty}>No dot plot yet: run markers first.<//>`
        : data.err ? html`<${Empty}>${data.err}<//>`
        : !d ? html`<p class="muted" role="status">Loading dot plot…</p>`
        : n === 0 ? html`<${Empty}>No gene passes the test for these contrasts.<//>`
        : html`
          <${DotCanvas} d=${d} top=${n_} />
          <p class="hint">Dot size: share of cells in the group that detect the gene. Colour: mean expression,
            scaled to the highest group mean of that gene (light to dark).</p>`}
    </section>`;
}

function DotCanvas({ d, top }) {
  const ref = useCanvas((ctx, w, h, th) => drawDot(ctx, w, h, th, d), [d]);
  return html`<canvas ref=${ref} class="plot" role="img" style=${`height:${Math.max(220, 40 + d.genes.length * 18)}px`}
    aria-label=${`Dot plot of the top ${top} genes per contrast across ${d.groups.length} groups`}></canvas>`;
}

function drawDot(ctx, w, h, th, d) {
  const G = d.groups.length, N = d.genes.length;
  const left = Math.min(120, Math.max(70, w * 0.35));
  const box = { l: left, r: w - 12, t: 26, b: h - 8 };
  const fx = lin(-0.5, G - 0.5, box.l, box.r), fy = lin(-0.5, N - 0.5, box.t, box.b);
  const rMax = Math.max(2, Math.min(9, ((box.b - box.t) / N) / 2 * 0.9, ((box.r - box.l) / G) / 2 * 0.9));
  ctx.font = '11px system-ui, sans-serif';
  ctx.fillStyle = th.muted; ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
  d.groups.forEach((g, k) => ctx.fillText(`group ${g}`, fx(k), box.t - 6));
  ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  d.genes.forEach((g, i) => {
    ctx.fillStyle = th.fg;
    ctx.fillText(g.gene, box.l - 8, fy(i));
    const t = M.dotColourT(d.mean[i]);
    for (let k = 0; k < G; k++) {
      ctx.beginPath();
      ctx.fillStyle = M.dotFill(t[k]);
      ctx.arc(fx(k), fy(i), M.dotRadius(d.pct[i][k], rMax), 0, 2 * Math.PI);
      ctx.fill();
      ctx.strokeStyle = th.grid; ctx.stroke();
    }
  });
}

// ---- decisions ------------------------------------------------------------------------------

function DecisionsBox({ ran, tool, diag }) {
  if (!ran) return null;
  const sig = (tool.counts && tool.counts.significant) || {};
  const warnings = tool.warnings || [];
  return html`
    <section class="plotbox" aria-labelledby="mk-dec-h">
      <header><b id="mk-dec-h">Decisions</b></header>
      <dl class="facts">
        <dt>p-value adjustment</dt>
        <dd>${diag.p_adjust === 'holm' ? 'Holm' : 'Benjamini-Hochberg'}: ${diag.p_adjust_rule}</dd>
        <dt>Caveat</dt><dd>${M.pCaveat(runTest(diag))}</dd>
        <dt>Significant (p_adj below 0.05)</dt>
        <dd>${Object.keys(sig).length ? Object.entries(sig).map(([k, v]) => `${k}: ${v}`).join('; ') : 'none'}</dd>
        <dt>Warnings</dt><dd>${warnings.length ? warnings.join('; ') : 'none'}</dd>
      </dl>
    </section>`;
}

/** The test of the last run, for the p-value note. */
function runTest(diag) {
  return (diag.test && diag.test.name) || 'wilcoxon';
}

/** Runtime estimate next to Run (mast and pseudobulk). A rough model, not a measurement: see RUNTIME_MODEL. */
export function RuntimeEstimate() {
  const p = state.wf.parameters.markers || {};
  const test = p.test || 'wilcoxon';
  const modelled = test === 'mast' || test === 'pseudobulk';
  const groupby = p.groupby || 'leiden';
  const groups = useData(() => (modelled ? api.markersGroups(groupby) : Promise.resolve(null)), [test, groupby, p.metadata]);
  const features = (state.wf.tool_decisions && state.wf.tool_decisions.features) || {};
  const storeGenes = (features.counts && features.counts.genes_kept) || 0;
  if (!modelled || !groups.data || !storeGenes) return null;
  const list = M.effectiveContrasts(p.contrasts || [], groups.data.groups.map((g) => g.id));
  const { cellsA, cellsB } = M.contrastCells(list, groups.data.groups);
  const col = groups.data.columns.find((c) => c.name === p.sample);
  if (test === 'pseudobulk' && !col) return html`<span class="muted">Choose a sample column for an estimate.</span>`;
  const sec = M.estimateRuntime(test, {
    genes: storeGenes * M.TESTED_SHARE, cellsA, cellsB,
    profiles: 2 * list.length * (col ? col.n_distinct : 0),
    threads: state.wf.settings.threads,
  });
  return html`<span class="estimate">${M.fmtEstimate(sec)} <span class="muted">estimate from a rough model, not measured</span></span>`;
}
