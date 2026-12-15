// The documentation side panel behind the `?` links: fetches /docs/<rel> and renders the markdown.
import { html, useEffect, useRef, useState } from './vendor.js';
import { state, update } from './store.js';
import { api } from './api.js';
import { renderMarkdown, docTarget } from './lib/markdown.js';

/** Open a document in the panel: target {rel, hash?, focus?} (see docTarget in lib/markdown.js). */
export function openDoc(target) {
  update({ doc: { ...target, prev: state.doc && state.doc.rel !== target.rel ? state.doc : state.doc && state.doc.prev } });
}
export const closeDoc = () => update({ doc: null });

/** A `doc` string of the schema as a button that opens the panel, or plain text when the server has no such file. */
export function DocLink({ doc }) {
  const t = docTarget(doc);
  if (!t) return html`<span class="doc" title="a path in the repository">${doc}</span>`;
  return html`<button type="button" class="link doc" title="open in the side panel" onClick=${() => openDoc(t)}>${doc}</button>`;
}

function scrollTo(root, d, hash) {
  let el = null;
  if (hash) el = root.querySelector('#' + CSS.escape(hash));
  else if (d.focus) {
    // "README cellQC-rna": the row of the tools table whose first cell is that tool
    el = [...root.querySelectorAll('tr')].find((tr) => tr.firstElementChild && tr.firstElementChild.textContent.trim() === d.focus);
    if (el) el.classList.add('focus-row');
  }
  if (el) el.scrollIntoView({ block: 'start' }); else root.scrollTop = 0;
}

export function DocPanel({ doc: d }) {
  const [view, setView] = useState({ rel: null, html: '', err: '' });
  const body = useRef(null), close = useRef(null);
  useEffect(() => {
    let live = true;
    api.doc(d.rel)
      .then((t) => live && setView({ rel: d.rel, html: renderMarkdown(t, d.rel), err: '' }))
      .catch((e) => live && setView({ rel: d.rel, html: '', err: e.message }));
    return () => { live = false; };
  }, [d.rel]);
  useEffect(() => { if (body.current && view.rel === d.rel) scrollTo(body.current, d, d.hash); }, [view.rel, d.rel, d.hash, d.focus]);
  useEffect(() => { close.current && close.current.focus(); }, [d.rel]);
  useEffect(() => {
    const onKey = (e) => { if (e.key === 'Escape') closeDoc(); };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, []);
  const onClick = (e) => {
    const a = e.target.closest('a[data-doc]');
    if (!a || e.ctrlKey || e.metaKey || e.shiftKey || e.button) return;   // modified clicks open the raw file in a new tab
    e.preventDefault();
    openDoc({ rel: a.dataset.doc, hash: a.dataset.hash || undefined });
  };
  const loading = view.rel !== d.rel;
  return html`<aside class="docpanel" aria-label="documentation">
    <header>
      ${d.prev && html`<button type="button" class="small" onClick=${() => update({ doc: d.prev })}>Back</button>`}
      <b>${d.rel}</b>
      <a href=${'/docs/' + d.rel} target="_blank" rel="noopener" class="muted">open raw in a new tab</a>
      <span class="spacer"></span>
      <button type="button" ref=${close} onClick=${closeDoc} title="Esc">Close</button>
    </header>
    <div class="md" ref=${body} onClick=${onClick} tabindex="0">
      ${loading && !view.err ? html`<p class="muted">Loading...</p>` : null}
      ${view.err ? html`<div class="note note-error">${view.err}</div>` : null}
      ${!loading && !view.err ? html`<div dangerouslySetInnerHTML=${{ __html: view.html }}></div>` : null}
    </div>
  </aside>`;
}
