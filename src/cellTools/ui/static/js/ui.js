// Small shared components.
import { html, useState, useEffect } from './vendor.js';

export const Chip = ({ kind, children, title }) => html`<span class=${'chip chip-' + kind} title=${title || ''}>${children}</span>`;

export function Segmented({ value, options, onChange, label }) {
  return html`<div class="seg" role="group" aria-label=${label}>
    ${options.map(([v, text]) => html`<button type="button" class=${v === value ? 'on' : ''} aria-pressed=${v === value} onClick=${() => onChange(v)}>${text}</button>`)}
  </div>`;
}

/** A number box that lets the user type "0." without being rewritten. Empty = null when `nullable`. */
export function NumberInput({ value, onChange, nullable, integer, disabled, placeholder, id }) {
  const [text, setText] = useState(value === null || value === undefined ? '' : String(value));
  useEffect(() => {
    const cur = text.trim() === '' ? null : Number(text);
    if (cur !== value && !(Number.isNaN(cur) && typeof value !== 'number')) setText(value === null || value === undefined ? '' : String(value));
  }, [value]);
  return html`<input id=${id} type="number" step=${integer ? 1 : 'any'} class="num" value=${text} disabled=${disabled} placeholder=${placeholder}
    onInput=${(e) => {
      const t = e.target.value;
      setText(t);
      if (t.trim() === '') { if (nullable) onChange(null); return; }
      const n = Number(t);
      if (Number.isFinite(n) && (!integer || Number.isInteger(n))) onChange(n);
    }} />`;
}

export const Note = ({ n }) => (n && n.text ? html`<div class=${'note note-' + n.kind} role=${n.kind === 'error' ? 'alert' : 'status'}>${n.text}</div>` : null);

/** Load something async whenever `deps` change; {data, err, loading}. A 404 message is the API's "run X first". */
export function useData(loader, deps) {
  const [s, set] = useState({ data: null, err: '', loading: true });
  useEffect(() => {
    let live = true;
    set((o) => ({ ...o, loading: true }));
    Promise.resolve().then(loader).then((data) => live && set({ data, err: '', loading: false }), (e) => live && set({ data: null, err: e.message, loading: false }));
    return () => { live = false; };
  }, deps);
  return s;
}

export const Empty = ({ children }) => html`<div class="empty">${children}</div>`;
