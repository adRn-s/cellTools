import { html, render, useRef, useEffect, useState } from './vendor.js';
import { state, update, useStore } from './store.js';
import { api } from './api.js';
import { refresh, startSync, startJob, cancelJob, showLog, lockPhase, reopenPhase, setParam, saveFile, exportScript, loadFile, flush, applyEverywhere, clearCache, setVerbosity } from './actions.js';
import { OPT_IN_TEXT } from './lib/apply.js';
import { Chip, Note, useData, Empty } from './ui.js';
import { splitWarnings } from './lib/markers.js';
import { ParamsForm } from './form.js';
import { DocPanel } from './docs.js';
import { Landing } from './landing.js';
import { QcScreen } from './screens/qc.js';
import { FeaturesScreen } from './screens/features.js';
import { DoubletsScreen } from './screens/doublets.js';
import { GraphScreen } from './screens/graph.js';
import { UmapScreen } from './screens/umap.js';
import { ClusterScreen } from './screens/cluster.js';
import { MarkersScreen, RuntimeEstimate } from './screens/markers.js';
import { AtacCountsScreen, AtacQcScreen, AtacFeaturesScreen, ClusterFactsScreen } from './screens/atac.js';
import { kindOf, hasSwitch, branchOf } from './lib/phase.js';

// Screens and copy per modality. The phases come from the schema; a phase without an entry has no screen.
// Every screen takes its phase as a prop, so the same screen serves each branch of the multiome.
const RNA_SCREENS = { qc: QcScreen, features: FeaturesScreen, doublets: DoubletsScreen, graph: GraphScreen, umap: UmapScreen, cluster: ClusterScreen, markers: MarkersScreen };
const ATAC_SCREENS = { counts: AtacCountsScreen, qc: AtacQcScreen, features: AtacFeaturesScreen, doublets: DoubletsScreen,
  graph: (p) => GraphScreen({ ...p, spectral: true }), umap: UmapScreen, cluster: ClusterFactsScreen };
// multiome: the RNA and ATAC phases reuse their modality's screen; the joint phases take the shared screens.
const JOINT_SCREENS = { doublets: DoubletsScreen, wnn: (p) => GraphScreen({ ...p, spectral: true }), umap: UmapScreen, cluster: ClusterFactsScreen };
const prefixed = (prefix, screens) => Object.fromEntries(Object.entries(screens).map(([k, v]) => [prefix + k, v]));
const SCREENS = { rna: RNA_SCREENS, atac: ATAC_SCREENS,
  multiome: { ...prefixed('rna_', RNA_SCREENS), ...prefixed('atac_', ATAC_SCREENS), ...JOINT_SCREENS } };
// The phase of the modality's QC screen: the Continue button and the first screen.
const qcScreenPhase = () => state.phases.find((p) => kindOf(p) === 'qc');

const isActive = (p) => !hasSwitch(state.wf, p) || state.wf.parameters[p].enabled;
const jobRunning = () => state.job && ['queued', 'running'].includes(state.job.state);

function statusChips(phase) {
  const wf = state.wf;
  const out = [];
  if (!isActive(phase)) return [['off', 'off', 'switched off']];
  const st = wf.status[phase];
  out.push([st, st, { open: 'editable', locked: 'frozen: reopen to edit', stale: 'an earlier phase was reopened' }[st]]);
  if (!wf.is_current[phase]) out.push(['run', 'run needed', wf.runs[phase] ? 'the parameters or an earlier phase changed since the last run' : 'not run yet']);
  return out;
}

const go = (s) => { location.hash = s; };

function RailRow({ p }) {
  const wf = state.wf;
  return html`<div class=${'rail-row' + (state.screen === p ? ' on' : '')}>
    <button type="button" class=${'rail-item' + (state.screen === p ? ' on' : '')} aria-current=${state.screen === p ? 'page' : null} onClick=${() => go(p)}>
      <span class="rail-name">${state.titles[p]}${state.job && state.job.phase === p && jobRunning() ? html` <span class="spin" aria-label="running"></span>` : ''}</span>
      <span class="chips">${statusChips(p).map(([k, t, tip]) => html`<${Chip} kind=${k} title=${tip}>${t}</${Chip}>`)}</span>
    </button>
    ${hasSwitch(wf, p) && html`<label class="toggle rail-toggle" title="run doublet detection"><input type="checkbox" checked=${wf.parameters[p].enabled} disabled=${wf.status[p] === 'locked'}
      onChange=${(e) => { setParam(p, 'enabled', e.target.checked, { immediate: true }); }} /> use</label>`}
  </div>`;
}

// Multiome: the phases of each branch in a group that opens and closes. A closed group shows in its
// header what its rows would: how many phases are locked, how many need a run, and a running job.
const GROUP_TITLES = { rna: 'RNA', atac: 'ATAC', joint: 'Multiome' };
const GROUPS_KEY = 'cellstudio.railGroups';
function RailGroup({ branch, phases, open, onToggle }) {
  const wf = state.wf;
  const active = phases.filter(isActive);
  const locked = active.filter((p) => wf.status[p] === 'locked').length;
  const toRun = active.filter((p) => !wf.is_current[p]).length;
  const running = jobRunning() && phases.includes(state.job.phase);
  const here = phases.includes(state.screen);
  const id = 'rail-group-' + branch;
  return html`<div class="rail-group">
    <button type="button" class=${'rail-group-head' + (here && !open ? ' on' : '')} aria-expanded=${open} aria-controls=${id} onClick=${onToggle}>
      <span class="rail-caret" aria-hidden="true">▸</span>
      <span class="rail-group-name">${GROUP_TITLES[branch]}</span>
      ${running && html`<span class="spin" aria-label="running"></span>`}
      ${!open && html`<span class="chips">
        <${Chip} kind=${locked === active.length ? 'locked' : 'open'} title="locked phases of the ones switched on">${locked}/${active.length} locked</${Chip}>
        ${toRun > 0 && html`<${Chip} kind="run" title="phases whose last run is missing or not current">${toRun} to run</${Chip}>`}
      </span>`}
    </button>
    <div id=${id} class="rail-group-body" hidden=${!open}>${phases.map((p) => html`<${RailRow} p=${p} key=${p} />`)}</div>
  </div>`;
}

function Rail() {
  const wf = state.wf;
  const fp = wf.settings.input_sha256;
  const multi = state.session.modality === 'multiome';
  const branches = multi ? [...new Set(state.phases.map(branchOf))] : [];
  const here = branchOf(state.screen || '');
  // First visit in this tab: only the group of the shown phase is open. Later the user's choice stays
  // for the tab (like the run bar), and going to a phase (Continue, a link, the URL) opens its group.
  const [open, setOpen] = useState(() => {
    try { const s = JSON.parse(sessionStorage.getItem(GROUPS_KEY)); if (s && typeof s === 'object') return s; } catch (e) { /* default */ }
    return Object.fromEntries(['rna', 'atac', 'joint'].map((b) => [b, b === here]));
  });
  useEffect(() => { if (here && !open[here]) setOpen({ ...open, [here]: true }); }, [state.screen]);
  useEffect(() => { sessionStorage.setItem(GROUPS_KEY, JSON.stringify(open)); }, [open]);
  return html`<nav class="rail" aria-label="phases">
    <button type="button" class=${'rail-item' + (state.screen === 'input' ? ' on' : '')} onClick=${() => go('input')}>
      <span class="rail-name">Input</span>
      <span class="chips">${fp ? html`<${Chip} kind=${wf.input_ok ? 'locked' : 'error'}>${wf.input_ok ? 'fingerprinted' : 'changed!'}</${Chip}>` : html`<${Chip} kind="run">no fingerprint</${Chip}>`}</span>
    </button>
    ${multi
      ? branches.map((b) => html`<${RailGroup} key=${b} branch=${b} phases=${state.phases.filter((p) => branchOf(p) === b)}
          open=${!!open[b]} onToggle=${() => setOpen({ ...open, [b]: !open[b] })} />`)
      : state.phases.map((p) => html`<${RailRow} p=${p} key=${p} />`)}
  </nav>`;
}

function PhaseBar({ phase }) {
  const wf = state.wf;
  const busy = jobRunning();
  const mine = busy && state.job.phase === phase;
  const st = wf.status[phase];
  return html`<header class="phase-head">
    <div><h2>${state.titles[phase]}</h2><p class="muted">${state.blurbs[phase]}</p></div>
    <div class="buttons">
      ${statusChips(phase).map(([k, t, tip]) => html`<${Chip} kind=${k} title=${tip}>${t}</${Chip}>`)}
      <button type="button" class="primary" disabled=${busy || st === 'locked' || !isActive(phase) || !!state.runBlock[phase]} title=${state.runBlock[phase] || ''} onClick=${() => startJob(phase, 'run')}>${state.wf.cache.hit[phase] && !state.wf.is_current[phase] ? 'Load cached result' : 'Run'}</button>
      ${phase === 'markers' && html`<${RuntimeEstimate} />`}
      <button type="button" onClick=${() => { setBarOpen(true); showLog(phase); }} title="show the last run of this phase in the run bar">Log</button>
      ${mine && html`<button type="button" class="danger" onClick=${cancelJob}>Cancel</button>`}
      ${st === 'locked'
        ? html`<button type="button" disabled=${mine} onClick=${() => reopenPhase(phase)}>Reopen</button>`
        : html`<button type="button" disabled=${mine || !isActive(phase)} onClick=${() => lockPhase(phase)}>Lock</button>`}
    </div>
    <${Note} n=${state.notes[phase]} />
    ${st === 'stale' && html`<div class="note note-info">An earlier phase was reopened, so this one is stale. Run it again, then lock.</div>`}
  </header>`;
}

// The run bar: one strip under every screen, so the running (or last) job is visible from any phase.
const BAR_KEY = 'cellstudio.runBar';
let setBarOpen = () => {};  // set by RunBar while mounted; PhaseBar's Log button opens the bar through it
function RunBar() {
  const j = state.job;
  const [open, setOpen] = useState(() => sessionStorage.getItem(BAR_KEY) !== 'closed');
  const ref = useRef(null), atBottom = useRef(true);
  useEffect(() => { setBarOpen = setOpen; return () => { setBarOpen = () => {}; }; }, []);
  useEffect(() => { sessionStorage.setItem(BAR_KEY, open ? 'open' : 'closed'); }, [open]);
  // follow new lines only while the reader is at the bottom; scrolling up to read stays put
  useEffect(() => { if (ref.current && atBottom.current) ref.current.scrollTop = ref.current.scrollHeight; }, [j && j.id, j && j.lines.length]);
  const title = !j ? '' : j.kind === 'fingerprint' ? 'fingerprint' : j.kind === 'explore' ? (kindOf(j.phase) === 'qc' ? 'QC layout of all cells' : 'cluster sweep') : state.titles[j.phase] + ' run';
  const cmd = j ? (j.lines.find((l) => l.startsWith('$ ')) || j.lines[0] || '') : '';
  const onScroll = (e) => { const p = e.target; atBottom.current = p.scrollHeight - p.scrollTop - p.clientHeight < 24; };
  return html`<section class="log" aria-label="run log">
    <div class="log-head">
      <button type="button" class="log-toggle" aria-expanded=${open} aria-controls="run-log-body" onClick=${() => setOpen(!open)}>${open ? 'Hide' : 'Show'} log</button>
      <label class="log-verbosity" title="How much the tools write to the log of the next run. It never changes a result.">verbosity
        <select value=${state.wf.settings.verbosity} disabled=${jobRunning()} onChange=${(e) => setVerbosity(e.target.value)}>
          <option value="low">low</option><option value="medium">medium (-v)</option><option value="high">high (-vv)</option>
        </select></label>
      ${j ? html`<b class="log-title">${title}</b>
        <${Chip} kind=${j.state === 'done' ? 'locked' : j.state === 'running' || j.state === 'queued' ? 'run' : j.state === 'saved' ? 'open' : 'error'}>${j.state === 'saved' ? 'last run' : queuedLabel(j)}</${Chip}>
        ${jobRunning() && html`<span class="spin" aria-hidden="true"></span>`}
        <code class="log-cmd" title=${cmd}>${cmd}</code>`
        : html`<span class="muted">No run yet. The command and log of a run show here from any phase.</span>`}
    </div>
    <pre id="run-log-body" ref=${ref} hidden=${!open} tabindex="0" aria-label="run log output" onScroll=${onScroll}>${j ? j.lines.join('\n') : ''}</pre>
  </section>`;
}


function PhaseScreen({ phase }) {
  const Screen = SCREENS[state.session.modality][phase];
  // the tools' decisions.json come with the workflow state: rules of each auto, warnings of the run
  const td = state.wf.tool_decisions, rules = (td[phase] || {}).rules;
  const warnings = (state.wf.warnings[phase] || []).filter((w) => !(kindOf(phase) === 'umap' && w.includes('wrote no decisions.json')));  // the umap stage writes none by design
  const { small, other } = splitWarnings(warnings);
  // use_pcs is resolved by the graph tool: its rule belongs to the features form
  const g = kindOf(phase) === 'features' && td.graph ? td.graph : null;
  return html`<div class="phase">
    <${PhaseBar} phase=${phase} />
    ${other.map((w) => html`<div class="note note-warn">${w}</div>`)}
    ${small.length ? html`<details class="note note-warn"><summary>${small.length} contrasts have a small side</summary>${small.map((w) => html`<p>${w}</p>`)}</details>` : null}
    <div class="phase-body"><div class="viz"><${Screen} phase=${phase} /></div>
      <aside><${ParamsForm} phase=${phase} rules=${{ ...(rules || {}), ...(g && g.rules.use_pcs ? { use_pcs: g.rules.use_pcs } : {}) }} /></aside></div>
  </div>`;
}

// A shared server runs one job at a time for everyone: a job may wait for those of other browsers.
const queuedLabel = (j) => j.state === 'queued' && j.position > 0 ? `queued, position ${j.position}` : j.state;

const mb = (b) => b >= 1e9 ? `${(b / 1e9).toFixed(1)} GB` : `${(b / 1e6).toFixed(1)} MB`;

function CacheCard() {
  const c = state.wf.cache, busy = jobRunning();
  if (c.shared) return html`<section class="card">
    <h3>Cache of earlier results</h3>
    <p>Results computed on this server are kept for everyone who uses it. Going back to values you (or anyone else, on the same input) already tried loads the result in under a second instead of computing it again. A result unused for 30 days is dropped, and the least recently used ones go first once the cache is over its limit; the results shown in any open analysis are never dropped.</p>
    ${c.enabled ? html`<dl class="facts"><dt>size</dt><dd>${mb(c.bytes)} in ${c.entries} results (${mb(c.in_use_bytes)} shown now), limit ${mb(c.limit_bytes)}</dd></dl>`
      : html`<p class="muted">The cache is off (cellStudio was started with <code>--cache-size 0</code>).</p>`}
  </section>`;
  return html`<section class="card">
    <h3>Cache of earlier results</h3>
    <p>A result computed for some parameter values stays in <code>${state.wf.settings.outdir}/cache</code>. Going back to values you already tried loads it in under a second instead of computing it again. Old results are dropped, least recently used first, once the cache is over its limit; the results shown now are never dropped.</p>
    ${c.enabled ? html`<dl class="facts"><dt>size</dt><dd>${mb(c.bytes)} in ${c.entries} results (${mb(c.in_use_bytes)} shown now), limit ${mb(c.limit_bytes)}</dd></dl>
      <div class="buttons"><button type="button" disabled=${busy || !c.entries} title="Delete the cached results. Results shown now stay as plain files; running a phase again computes it." onClick=${clearCache}>Clear cache</button></div>`
      : html`<p class="muted">The cache is off (cellStudio was started with <code>--cache-size 0</code>).</p>`}
  </section>`;
}

function InputScreen() {
  const wf = state.wf, st = wf.settings, busy = jobRunning();
  const gb = (st.input_bytes / 1e6).toFixed(1);
  return html`<div class="phase"><header class="phase-head"><div><h2>Input</h2><p class="muted">First step of an analysis.</p></div></header>
    <section class="card">
      <h3>Fingerprint of the input</h3>
      <p>We make a fingerprint of the file contents to keep reproducibility: a colleague loading your saved workflow can check they start from the same data, even if the file lives elsewhere.</p>
      <dl class="facts"><dt>file</dt><dd><code>${st.input}</code></dd>
        <dt>sha256</dt><dd>${st.input_sha256 ? html`<code class="hash">${st.input_sha256}</code>` : html`<span class="muted">not taken yet</span>`}</dd>
        ${st.input_sha256 && html`<dt>size</dt><dd>${gb} MB</dd>`}
        <dt>output directory</dt><dd><code>${st.outdir}</code></dd></dl>
      ${!wf.input_ok && html`<div class="note note-error">The file's contents differ from the saved fingerprint.</div>`}
      <div class="buttons"><button type="button" class="primary" disabled=${busy} onClick=${() => startJob('input', 'fingerprint')}>${st.input_sha256 ? 'Take it again' : 'Take fingerprint'}</button>
        ${st.input_sha256 && html`<button type="button" onClick=${() => { location.hash = qcScreenPhase(); }}>Continue to QC</button>`}</div>
      <${Note} n=${state.notes.input} />
    </section>
    <${CacheCard} />
  </div>`;
}

const MAX_WORKFLOW_BYTES = 256 * 1024;   // as the server: a workflow file is a few KB

function LoadDialog({ dlg }) {
  const [path, setPath] = useState(''), [input, setInput] = useState(''), [outdir, setOutdir] = useState(''), [err, setErr] = useState('');
  const [picked, setPicked] = useState(null);   // {name, content, format}: a file the browser read
  const fileBox = useRef(null);
  const pick = async (e) => {
    const f = e.target.files[0];
    setPicked(null);
    if (!f) return;
    if (f.size > MAX_WORKFLOW_BYTES) { e.target.value = ''; setErr(`${f.name} is larger than ${MAX_WORKFLOW_BYTES / 1024} KiB: not a workflow file.`); return; }
    setErr('');
    setPicked({ name: f.name, content: await f.text(), format: /\.json$/i.test(f.name) ? 'json' : 'yaml' });
  };
  return html`<dialog ref=${dlg}><form method="dialog" onSubmit=${async (e) => {
    e.preventDefault();
    try {
      await loadFile(picked ? { content: picked.content, format: picked.format } : { path }, input, outdir);
      setErr(''); setPicked(null); if (fileBox.current) fileBox.current.value = ''; dlg.current.close();
    } catch (x) { setErr(x.message); }
  }}>
    <h3>Load a workflow file</h3>
    <p class="muted">Pick a .yaml or .json file from this computer, or give the path of a file on the machine that runs cellStudio. Give your own input and output paths if the file comes from a colleague; the input is checked against the saved fingerprint.</p>
    <label>file from this computer <input type="file" ref=${fileBox} accept=".yaml,.yml,.json" onChange=${pick} /></label>
    <label>or path on the server <input type="text" value=${path} onInput=${(e) => setPath(e.target.value)} required=${!picked} disabled=${!!picked} placeholder="/path/to/workflow.yaml" /></label>
    <label>input (optional) <input type="text" value=${input} onInput=${(e) => setInput(e.target.value)} /></label>
    <label>output directory (optional) <input type="text" value=${outdir} onInput=${(e) => setOutdir(e.target.value)} /></label>
    ${err && html`<div class="note note-error">${err}</div>`}
    <div class="buttons"><button type="submit" class="primary">Load</button><button type="button" onClick=${() => dlg.current.close()}>Cancel</button></div>
  </form></dialog>`;
}

function App() {
  useStore();
  const dlg = useRef(null);
  // Ctrl+. (Cmd+. on a Mac) cancels the running job from every screen
  useEffect(() => {
    const onKey = (e) => { if ((e.ctrlKey || e.metaKey) && e.key === '.' && jobRunning()) { e.preventDefault(); cancelJob(); } };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, []);
  if (state.session && !state.session.modality) return html`<${Landing} onStart=${init} />`;
  if (!state.wf || !state.schema || !state.screen) return html`<div class="empty">Loading...</div>`;
  const screen = state.screen;
  return html`<div class="shell">
    <header class="top"><h1>cellStudio</h1><span class="muted">${state.session.modalities.find((m) => m.name === state.session.modality).label} workflow</span>
      <span class="muted build" title="cellStudio build (git commit)">${state.session.build}</span>
      <div class="spacer"></div>
      <button type="button" disabled=${jobRunning()} title=${OPT_IN_TEXT + '. Edits the forms of every open or stale phase; runs nothing.'} onClick=${applyEverywhere}>Use auto rules everywhere (opt-in, not the defaults)</button>
      <button type="button" onClick=${() => saveFile('yaml')} title="download the shareable workflow file">Save .yaml</button>
      <button type="button" onClick=${() => saveFile('json')}>Save .json</button>
      <button type="button" onClick=${() => dlg.current.showModal()}>Load</button>
      <button type="button" onClick=${exportScript} title="the shell commands that reproduce the analysis">Export script</button>
      ${jobRunning() && html`<button type="button" class="danger" onClick=${cancelJob} title="Cancel the running job (Ctrl+.)">Cancel job</button>`}
      <${Note} n=${state.notes._} />
    </header>
    <${Rail} />
    <main>${screen === 'input' ? html`<${InputScreen} />` : html`<${PhaseScreen} phase=${screen} key=${screen} />`}</main>
    <${RunBar} />
    <${LoadDialog} dlg=${dlg} />
    ${state.doc && html`<${DocPanel} doc=${state.doc} />`}
  </div>`;
}

function route() {
  const h = location.hash.slice(1);
  update({ screen: h === 'input' || state.phases.includes(h) ? h : state.screen });
}

async function init() {
  const s = await api.schema();
  update({ schema: s.schema, phases: s.phases, titles: s.titles, blurbs: s.blurbs, statusLabels: s.status_labels });
  await refresh();
  update({ screen: state.wf.settings.input_sha256 ? qcScreenPhase() : 'input' });
  route();
  window.addEventListener('hashchange', route);
  startSync();
}

async function boot() {
  update({ session: await api.session() });
  if (state.session.modality) await init();
}

render(html`<${App} />`, document.getElementById('app'));
boot().catch((e) => { document.getElementById('app').textContent = 'Cannot reach the cellStudio server: ' + e.message; });
