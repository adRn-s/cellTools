// Everything the UI does to the server: parameter edits, jobs, lock/reopen, files.
import { api } from './api.js';
import { state, update, note } from './store.js';

const dirty = {};   // phase -> {name: value} not yet sent
let timer = 0;

function mergeDirty(wf) {
  for (const [p, vals] of Object.entries(dirty)) wf[p] = { ...wf[p], ...vals };
  return wf;
}

export async function refresh() {
  const wf = mergeDirty(await api.workflow());
  update({ wf });
  if (wf.job && (!state.job || state.job.id !== wf.job.id)) attachJob(wf.job.id, wf.job.phase, wf.job.kind);
}

/** Change a parameter now in the UI; it goes to the server shortly after (a drag sends once). */
export function setParam(phase, name, value, { immediate = false } = {}) {
  update({ wf: { ...state.wf, [phase]: { ...state.wf[phase], [name]: value } } });
  dirty[phase] = { ...dirty[phase], [name]: value };
  clearTimeout(timer);
  timer = setTimeout(flush, immediate ? 0 : 350);
}

export async function flush() {
  clearTimeout(timer);
  for (const phase of Object.keys(dirty)) {
    const values = dirty[phase];
    delete dirty[phase];
    try { note(phase, 'error', ''); update({ wf: await api.setParams(phase, values) }); }
    catch (e) { note(phase, 'error', e.message); await refresh(); }
  }
}

export async function startJob(phase, kind) {
  note(phase, 'error', '');
  await flush();
  try {
    const { id } = kind === 'fingerprint' ? await api.fingerprint() : kind === 'explore' ? await api.explore(phase) : await api.run(phase);
    attachJob(id, phase, kind);
  } catch (e) { note(phase, 'error', e.message); }
}

let source = null;
export function attachJob(id, phase, kind) {
  if (source) source.close();
  const job = { id, phase, kind, state: 'running', lines: [] };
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
    else if (ev.type === 'state') {
      job.state = ev.state;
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

async function lockAction(phase, fn) {
  note(phase, 'error', '');
  await flush();
  try { update({ wf: await fn(phase) }); } catch (e) { note(phase, 'error', e.message); }
  await refresh();
}
export const lockPhase = (p) => lockAction(p, api.lock);
export const reopenPhase = (p) => lockAction(p, api.reopen);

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
export async function loadFile(path, input, outdir) {
  await api.load(path, input, outdir);
  await refresh();
  update({ dataVersion: state.dataVersion + 1 });
}
