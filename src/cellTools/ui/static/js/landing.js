import { html, useState } from './vendor.js';
import { state, update, useStore } from './store.js';
import { api } from './api.js';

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
  </form></main>`;
}
