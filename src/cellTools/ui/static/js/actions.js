// Everything the UI does to the server: parameter edits, jobs, lock/reopen, files.
import { api } from './api.js';
import { state, update, note } from './store.js';
import { phaseFields } from './lib/fields.js';
import { hasSwitch } from './lib/phase.js';
import { computeChanges, describeChanges, autoRulesOf } from './lib/apply.js';
import * as M from './lib/markers.js';

const dirty = {};   // phase -> {name: value} not yet sent
let timer = 0;

function mergeDirty(wf) {
  for (const [p, vals] of Object.entries(dirty)) {
    if (p === 'explore') wf.explore = { ...wf.explore, cluster: { ...wf.explore.cluster, ...vals } };
    else wf.parameters = { ...wf.parameters, [p]: { ...wf.parameters[p], ...vals } };
  }
  return wf;
}

export async function refresh() {
  const wf = mergeDirty(await api.workflow());
  update({ wf });
  if (wf.running_job && (!state.job || state.job.id !== wf.running_job)) {
    const j = await api.job(wf.running_job);
    attachJob(j.id, j.phase || 'input', j.kind, j);
  }
}

// The server also changes under the browser (an agent over MCP sets parameters, runs and locks phases):
// poll the workflow, and take it over when it differs. Parameters still being edited are left alone.
let flushing = 0;
export async function syncOnce() {
  if (document.hidden || flushing || Object.keys(dirty).length) return;
  const before = state.wf;
  let wf;
  try { wf = await api.workflow(); } catch { return; }   // server gone: the next tick tries again
  if (flushing || Object.keys(dirty).length || JSON.stringify(wf) === JSON.stringify(before)) return;
  await refresh();
  if (JSON.stringify(wf.runs) !== JSON.stringify(before.runs)) update({ dataVersion: state.dataVersion + 1 });
}
export const startSync = (ms = 2000) => setInterval(syncOnce, ms);

/** Change a parameter now in the UI; it goes to the server shortly after (a drag sends once). */
export function setParam(phase, name, value, { immediate = false } = {}) {
  if (phase === 'explore') update({ wf: { ...state.wf, explore: { ...state.wf.explore, cluster: { ...state.wf.explore.cluster, [name]: value } } } });
  else update({ wf: { ...state.wf, parameters: { ...state.wf.parameters, [phase]: { ...state.wf.parameters[phase], [name]: value } } } });
  dirty[phase] = { ...dirty[phase], [name]: value };
  clearTimeout(timer);
  timer = setTimeout(flush, immediate ? 0 : 350);
}

export async function flush() {
  clearTimeout(timer);
  for (const phase of Object.keys(dirty)) {
    const values = phase === 'markers' ? M.sendable(dirty[phase], state.wf.parameters.markers.test) : dirty[phase];
    delete dirty[phase];
    flushing++;
    try { if ((state.notes[phase] || {}).kind === 'error') note(phase, 'error', ''); update({ wf: await api.setParams(phase, values) }); }
    catch (e) { note(phase, 'error', e.message); await refresh(); }
    finally { flushing--; }
  }
}

export async function startJob(phase, kind) {
  note(phase, 'error', '');
  await flush();
  try {
    const info = kind === 'fingerprint' ? await api.fingerprint() : kind === 'explore' ? await api.explore(phase) : await api.run(phase);
    attachJob(info.id, phase, kind, info);
  } catch (e) { note(phase, 'error', e.message); }
}

let source = null;
// info: the job as the server returned it (state, and position while it waits in the server's queue)
export function attachJob(id, phase, kind, info = {}) {
  if (source) source.close();
  const job = { id, phase, kind, state: info.state || 'running', position: info.position || 0, lines: [] };
  update({ job });
  const es = (source = api.events(id));
  const finish = async (st) => {
    es.close();
    job.state = st;
    update({});
    await refresh();
    update({ dataVersion: state.dataVersion + 1 });
    if (st === 'failed') note(phase, 'error', `the job failed (exit ${(await api.job(id)).exit}); see the log below`);
  };
  es.onmessage = (e) => {
    const ev = JSON.parse(e.data);
    if (ev.type === 'log') { job.lines.push(ev.line); if (job.lines.length > 2000) job.lines.splice(0, 500); update({}); }
    else if (ev.type === 'position') { job.position = ev.position; update({}); }
    else if (ev.type === 'state') {
      job.state = ev.state;
      if (ev.state !== 'queued') job.position = 0;
      if (['done', 'failed', 'cancelled'].includes(ev.state)) finish(ev.state); else update({});
    }
  };
  es.onerror = async () => {   // dropped connection: fall back to polling the job
    es.close();
    for (;;) {
      await new Promise((r) => setTimeout(r, 1000));
      try { const j = await api.job(id); if (['done', 'failed', 'cancelled'].includes(j.state)) return finish(j.state); } catch { /* server gone: keep trying */ }
    }
  };
}

export const cancelJob = async () => { try { await api.cancel(state.job.id); } catch (e) { note(state.job.phase, 'error', e.message); } };

// The Log button: the live panel while a job of this phase runs, else the saved output of its last job
// (<outdir>/logs/<phase>.log), which survives a page reload and a server restart.
export async function showLog(phase) {
  const j = state.job, live = j && ['queued', 'running'].includes(j.state);
  if (live && j.phase !== phase) { note(phase, 'info', `a ${j.phase} job is running; its log is shown`); return; }
  if (live) { document.querySelector('.log')?.scrollIntoView({ block: 'nearest' }); return; }
  if (j && j.phase === phase) { update({ job: null }); return; }   // shown: hide it
  try {
    const text = await api.phaseLog(phase);
    update({ job: { id: null, phase, kind: 'run', state: 'saved', lines: text.replace(/\n$/, '').split('\n') } });
    note(phase, 'info', '');
  } catch (e) { note(phase, 'info', e.status === 404 ? 'no log yet: run this phase first' : e.message); }
}

async function lockAction(phase, fn) {
  note(phase, 'error', '');
  await flush();
  try { update({ wf: await fn(phase) }); } catch (e) { note(phase, 'error', e.message); }
  await refresh();
}
export const lockPhase = (p) => lockAction(p, api.lock);
export const reopenPhase = (p) => lockAction(p, api.reopen);
export async function clearCache() {
  try { update({ wf: await api.clearCache() }); } catch (e) { note('_', 'error', e.message); }
}
// How much the tools write to the log of the next run (settings.verbosity: low, medium = -v, high = -vv).
export async function setVerbosity(value) {
  try { update({ wf: await api.setParams('settings', { verbosity: value }) }); }
  catch (e) { note('_', 'error', e.message); await refresh(); }
}

function download(blob, name) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
export async function saveFile(fmt) {
  await flush();
  const r = await fetch(api.saveUrl(fmt));
  download(await r.blob(), `workflow.${fmt === 'json' ? 'json' : 'yaml'}`);
}
export async function exportScript() {
  await flush();
  try { download(new Blob([await api.script()], { type: 'text/x-shellscript' }), 'workflow.sh'); }
  catch (e) { note('_', 'error', e.message); }
}
export async function loadFile(source, input, outdir) {
  await api.load(source, input, outdir);
  await refresh();
  update({ dataVersion: state.dataVersion + 1 });
}

// ---- "Use auto rules" / "Reset to defaults": edit the form, never run ---------------------------
export function applyToPhase(phase, mode) {
  const wf = state.wf;
  if (wf.status[phase] === 'locked') { note(phase, 'error', `phase ${phase} is locked: reopen it first`); return []; }
  const changes = computeChanges(phaseFields(state.schema, phase), wf.parameters[phase], mode);
  for (const c of changes) setParam(phase, c.name, c.to, { immediate: true });
  note(phase, 'info', describeChanges(changes));
  return changes;
}

/** Auto rules for every phase that is open or stale; locked ones are skipped and named. */
export function applyEverywhere() {
  const wf = state.wf, done = [], skipped = [];
  for (const p of state.phases) {
    if (hasSwitch(wf, p) && !wf.parameters[p].enabled) continue;
    if (!autoRulesOf(phaseFields(state.schema, p)).length) continue;
    if (wf.status[p] === 'locked') { skipped.push(p); continue; }
    const ch = applyToPhase(p, 'auto');
    if (ch.length) done.push(`${p}: ${ch.map((c) => `${c.name} ${c.from === null ? 'off' : c.from} -> ${c.to}`).join(', ')}`);
  }
  const text = (done.length ? 'changed: ' + done.join('; ') : 'nothing to change')
    + (skipped.length ? `. Skipped locked: ${skipped.join(', ')} (reopen to change them)` : '');
  note('_', 'info', text);
}
