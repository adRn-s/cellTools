import { html, useEffect, useState } from './vendor.js';
import { state, update, useStore } from './store.js';
import { api } from './api.js';

const gb = (b) => (b >= 1e9 ? `${(b / 1e9).toFixed(1)} GB` : `${Math.round(b / 1e6)} MB`);

// Public CELLxGENE datasets with RNA and ATAC. Download and peak calling run on this computer; "Open as multiome"
// then starts the session with the RNA file and fills the ATAC counts parameters.
function Examples({ onOpen }) {
  const [items, setItems] = useState(null);
  const [filter, setFilter] = useState('');
  const [err, setErr] = useState('');
  const load = () => api.examples().then(setItems, (x) => setErr(x.message));
  const busy = items && items.some((e) => e.state === 'downloading' || e.state === 'peaks');
  useEffect(() => { load(); }, []);
  useEffect(() => { if (!busy) return undefined; const t = setInterval(load, 1000); return () => clearInterval(t); }, [busy]);
  const get = (id) => api.downloadExample(id).then(load, (x) => setErr(x.message));
  const q = filter.trim().toLowerCase();
  const shown = (items || []).filter((e) => !q || [e.title, e.organism, e.tissue, e.disease].flat().join(' ').toLowerCase().includes(q));
  const label = (e) => (e.done_bytes >= e.total_bytes ? 'Call peaks' : e.done_bytes ? 'Resume download' : 'Download');
  return html`<section aria-labelledby="examples-h"><h2 id="examples-h">Public example datasets</h2>
    <p class="muted">Multiome (RNA + ATAC) datasets from CELLxGENE. The download and the peak calling (MACS3 per cell type) run on this computer. A download resumes after an interruption.</p>
    <label>Filter by title, species, tissue or disease
      <input type="text" value=${filter} onInput=${(e) => setFilter(e.target.value)} /></label>
    ${err && html`<div class="note note-error" role="alert">${err}</div>`}
    ${!items && !err && html`<p class="muted" role="status">Loading the catalog</p>`}
    ${items && !shown.length && html`<p class="muted">No dataset matches.</p>`}
    <ul class="examples">${shown.map((e) => html`<li key=${e.id}>
      <strong>${e.title}</strong>
      <span class="muted">${e.organism.join(', ')} | ${e.tissue.join(', ')} | ${e.disease.join(', ')} | ${(e.cell_count || 0).toLocaleString()} cells | ${gb(e.total_bytes)}</span>
      ${e.state === 'downloading' && html`<progress max=${e.total_bytes} value=${e.done_bytes} aria-label="Download progress"></progress> <span>${Math.round((100 * e.done_bytes) / e.total_bytes)}%</span>`}
      ${e.state === 'peaks' && html`<progress aria-label="Peak calling"></progress> <span role="status">Calling peaks with MACS3</span>`}
      ${e.state === 'error' && html`<span class="note note-error" role="alert">${e.error}</span>`}
      ${e.state === 'ready' && html`<button type="button" onClick=${() => onOpen(e)}>Open as multiome</button>`}
      ${(e.state === 'idle' || e.state === 'error') && html`<button type="button" onClick=${() => get(e.id)}>${label(e)}</button>`}
    </li>`)}</ul></section>`;
}

// First screen when cellStudio starts without --input: pick the modality and its input file, once.
export function Landing({ onStart }) {
  useStore();
  const choices = state.session.modalities;
  const [modality, setModality] = useState(choices[0].name);
  const [input, setInput] = useState('');
  const [err, setErr] = useState('');
  const [busy, setBusy] = useState(false);
  const chosen = choices.find((m) => m.name === modality);
  const start = async (e) => {
    e.preventDefault();
    setErr('');
    setBusy(true);
    try {
      await api.startSession({ modality, input: input.trim() });
      update({ session: await api.session() });
      await onStart();
    } catch (x) { setErr(x.message); } finally { setBusy(false); }
  };
  const open = async (e) => {
    setErr('');
    setBusy(true);
    try {
      await api.startSession({ modality: 'multiome', input: e.paths.rna });
      await api.setParams('atac_counts', { fragments: e.paths.fragments, peaks: e.paths.peaks, chrom_sizes: e.paths.chrom_sizes });
      if (e.organism.includes('Mus musculus')) await api.setParams('rna_qc', { mt_prefix: 'mt-' });
      update({ session: await api.session() });
      await onStart();
    } catch (x) { setErr(x.message); } finally { setBusy(false); }
  };
  return html`<main class="landing"><form onSubmit=${start}>
    <h1>cellStudio</h1>
    <p class="muted">Choose the kind of data. One session runs one analysis; restart cellStudio to start another.</p>
    <fieldset><legend>Modality</legend>
      ${choices.map((m) => html`<label class="card"><input type="radio" name="modality" value=${m.name} checked=${modality === m.name} onChange=${() => setModality(m.name)} />
        <strong>${m.label}</strong> <span class="muted">${m.summary}</span></label>`)}
    </fieldset>
    <label>${chosen.input_label} (path on the server, ${chosen.input_suffixes.join(' or ')})
      <input type="text" value=${input} onInput=${(e) => setInput(e.target.value)} required placeholder="/path/to/${'file' + chosen.input_suffixes[0]}" /></label>
    ${err && html`<div class="note note-error" role="alert">${err}</div>`}
    <div class="buttons"><button type="submit" class="primary" disabled=${busy || !input.trim()}>Start</button></div>
  </form><${Examples} onOpen=${open} /></main>`;
}
