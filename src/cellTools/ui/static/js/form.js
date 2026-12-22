// The parameters form of a phase, generated from GET /api/schema.
import { html, useState } from './vendor.js';
import { Chip, NumberInput, useData } from './ui.js';
import { phaseFields, describeField, label, resolvedOf, show } from './lib/fields.js';
import { setParam, applyToPhase } from './actions.js';
import { autoRulesOf, OPT_IN_TEXT } from './lib/apply.js';
import { DocLink } from './docs.js';
import { state, update } from './store.js';
import { api } from './api.js';
import * as M from './lib/markers.js';

function Guide({ spec, labels }) {
  const r = spec.recommend;
  return html`<div class="guide">
    <p>${spec.guide}</p>
    ${r && html`<p class="rec"><b>Recommendation:</b> ${r.rule}<br /><span class="muted">status: ${r.label}</span>
      ${r.doc && html` · <${DocLink} doc=${r.doc} />`}</p>`}
    ${spec.flag && html`<p class="muted">CLI flag <code>${spec.flag}</code></p>`}
  </div>`;
}

/** Sample column of pseudobulk: the usable columns of the groups route. */
function SampleSelect({ id, value, disabled }) {
  const groupby = state.wf.parameters.markers.groupby;
  const cols = useData(() => api.markersGroups(groupby), [groupby, state.wf.parameters.markers.metadata]);
  if (!cols.data) return html`<p class="muted">${cols.err || 'Loading columns…'}</p>`;
  const usable = cols.data.columns.filter((c) => c.usable);
  const cur = usable.some((c) => c.name === value) ? value : '';
  return html`<select id=${id} disabled=${disabled} onChange=${(e) => setParam('markers', 'sample', e.target.value || null, { immediate: true })}>
    <option value="" selected=${!cur}>(choose a column)</option>
    ${usable.map((c) => html`<option value=${c.name} selected=${c.name === cur}>${c.name} (${c.n_distinct} values)</option>`)}</select>`;
}

/** Picking pseudobulk also sends a sample column in the same PUT: the tool refuses pseudobulk without one. */
async function chooseTest(test) {
  const p = state.wf.parameters.markers;
  if (test === 'pseudobulk' && !p.sample) {
    const g = await api.markersGroups(p.groupby).catch(() => null);
    const usable = g ? g.columns.filter((c) => c.usable) : [];
    const pick = usable.find((c) => c.name !== 'leiden') || usable[0];
    if (pick) setParam('markers', 'sample', pick.name);
  }
  setParam('markers', 'test', test, { immediate: true });
}

function Control({ phase, name, spec, d, value, locked, resolved, disabled, unavailable }) {
  const set = (v, imm) => setParam(phase, name, v, { immediate: imm });
  const id = `f-${phase}-${name}`;
  const off = locked || disabled;
  if (phase === 'markers' && name === 'sample') return html`<${SampleSelect} id=${id} value=${value} disabled=${off} />`;
  if (d.kind === 'bool') return html`<input id=${id} type="checkbox" checked=${!!value} disabled=${off} onChange=${(e) => set(e.target.checked, true)} />`;
  if (d.kind === 'text') return html`<input id=${id} type="text" value=${value ?? ''} disabled=${off} onChange=${(e) => set(e.target.value, true)} />`;
  if (d.kind === 'enum') {
    const opts = [...(d.nullable ? [null] : []), ...(d.auto ? ['auto'] : []), ...d.options];
    const hint = unavailable && Object.keys(unavailable).length > 0;
    return html`<select id=${id} disabled=${off} aria-describedby=${hint ? `${id}-hint` : undefined}
      onChange=${(e) => (phase === 'markers' && name === 'test' ? chooseTest(e.target.value) : set(e.target.value === '' ? null : e.target.value, true))}>
      ${opts.map((o) => html`<option value=${o ?? ''} selected=${o === value} disabled=${!!(unavailable && unavailable[o])}
        title=${(unavailable && unavailable[o]) || ''}>${o ?? '(none)'}</option>`)}</select>`;
  }
  if (d.kind === 'numenum') {   // e.g. use_pcs: none, auto-*, or a number
    const isNum = typeof value === 'number';
    const opts = [...(d.nullable ? [['', '(none: all)']] : []), ...d.options.map((o) => [o, o]), ['#', 'a number']];
    return html`<span class="pair">
      <select id=${id} disabled=${off} onChange=${(e) => { const v = e.target.value; set(v === '' ? null : v === '#' ? (typeof resolved === 'number' ? resolved : 10) : v, true); }}>
        ${opts.map(([v, t]) => html`<option value=${v} selected=${isNum ? v === '#' : v === (value ?? '')}>${t}</option>`)}</select>
      ${isNum && html`<${NumberInput} value=${value} integer=${d.integer} disabled=${off} onChange=${(v) => v !== null && set(v)} />`}
    </span>`;
  }
  // number, optionally with auto and/or null
  const isAuto = value === 'auto';
  return html`<span class="pair">
    ${d.auto && html`<label class="toggle" title="let the tool choose the value from the data"><input type="checkbox" checked=${isAuto} disabled=${off}
      onChange=${(e) => set(e.target.checked ? 'auto' : typeof resolved === 'number' ? resolved : typeof spec.default === 'number' ? spec.default : null, true)} /> auto</label>`}
    <${NumberInput} id=${id} value=${isAuto ? null : value} nullable=${d.nullable} integer=${d.integer} disabled=${off || isAuto}
      placeholder=${isAuto ? 'auto' : d.nullable ? 'off' : ''} onChange=${(v) => set(v)} />
    ${isAuto && resolved !== undefined && html`<span class="resolved" title="the value the last run chose">→ ${show(resolved)}</span>`}
  </span>`;
}

/** Caveats printed next to a choice, keyed `phase.field`. The markers p_adjust note follows the test. */
const CAVEATS = {
  'markers.p_adjust': (wf) => `Both methods run over every gene of the store. ${M.pCaveat(wf.parameters.markers.test)}`,
};

function Field({ phase, name, spec, wf, locked, rules, unavailable }) {
  const [open, setOpen] = useState(false);
  const d = describeField(spec);
  const pending = !!spec.pending;
  const value = wf.parameters[phase][name];
  const resolved = resolvedOf(wf, phase, name, spec);
  const stale = !wf.is_current[spec.tool_phase || phase];
  return html`<div class=${'field' + (pending ? ' pending' : '')}>
    <div class="field-head">
      <label for=${`f-${phase}-${name}`}>${label(name)}</label>
      <button type="button" class="help" aria-expanded=${open} aria-label=${'help: ' + label(name)} onClick=${() => setOpen(!open)}>?</button>
      ${spec.recommend && html`<${Chip} kind="rec" title=${spec.recommend.rule}>${spec.recommend.label}</${Chip}>`}
    </div>
    <div class=${'field-body' + (value === 'auto' && stale ? ' stale-resolved' : '')}>
      <${Control} phase=${phase} name=${name} spec=${spec} d=${d} value=${value} locked=${locked} disabled=${pending} resolved=${resolved} unavailable=${unavailable} />
    </div>
    ${CAVEATS[`${phase}.${name}`] && html`<p class="caveat">${CAVEATS[`${phase}.${name}`](wf)}</p>`}
    ${name === 'test' && Object.keys(unavailable || {}).length > 0 && html`<p class="hint" id=${`f-${phase}-${name}-hint`}>Not available in this image: ${Object.values(unavailable).map((r) => r + '.').join(' ')}</p>`}
    ${pending && html`<div class="pending-note">not in the CLI yet</div>`}
    ${value === 'auto' && rules && rules[name] && html`<div class="muted rule">auto rule: ${rules[name]}</div>`}
    ${open && html`<${Guide} spec=${spec} />`}
  </div>`;
}

/** Buttons that edit the form: the opt-in auto rules of the phase, and the schema defaults. */
function RulesBar({ phase, fields, locked }) {
  const [open, setOpen] = useState(false);
  const rules = autoRulesOf(fields);
  const busy = state.job && ['queued', 'running'].includes(state.job.state);
  return html`<div class="rules-bar">
    <div class="buttons">
      ${rules.length > 0 && html`<button type="button" disabled=${locked || busy} title=${OPT_IN_TEXT} onClick=${() => applyToPhase(phase, 'auto')}>Use auto rules</button>`}
      <button type="button" disabled=${locked || busy} title="set every field of this phase to its default" onClick=${() => applyToPhase(phase, 'defaults')}>Reset to defaults</button>
      ${rules.length > 0 && html`<button type="button" class="help" aria-expanded=${open} aria-label="what the auto rules set" onClick=${() => setOpen(!open)}>?</button>`}
    </div>
    ${open && html`<div class="guide"><p><b>Opt-in rules, not the defaults.</b> The benchmarks did not show them beating the defaults on labelled data; use them to explore. This only edits the form, it does not run anything.</p>
      <ul>${rules.map((r) => html`<li><code>${r.name} = ${r.apply}</code>${r.doc && html` <${DocLink} doc=${r.doc} />`}</li>`)}</ul></div>`}
  </div>`;
}

/** `rules`: the `rules` of the phase's last decisions.json (how each auto was resolved). */
export function ParamsForm({ phase, rules }) {
  const wf = state.wf;
  const locked = wf.status[phase] === 'locked';
  // Engines of this machine, fetched once per mount of the form. A failed request counts as all available.
  const engines = useData(() => (phase === 'markers' ? api.markersEngines().catch(() => null) : Promise.resolve(null)), [phase]);
  const why = phase === 'markers' ? M.unavailableTests(engines.data) : {};
  const pbHidden = phase === 'markers' && wf.parameters.markers.test !== 'pseudobulk';
  // Lists (markers contrasts) and the markers groups fields have their own editor on the screen, not a text field here.
  const fields = phaseFields(state.schema, phase).filter((f) => f.spec.type !== 'array' && !(phase === 'markers' && ['groupby', 'metadata'].includes(f.name)) && !(pbHidden && M.pbOnly(f.name)));
  const adv = fields.filter((f) => f.spec.advanced);
  const main = fields.filter((f) => !f.spec.advanced);
  const render = (f) => html`<${Field} key=${f.name} phase=${phase} name=${f.name} spec=${f.spec} wf=${wf} locked=${locked} rules=${rules} unavailable=${f.name === 'test' ? why : null} />`;
  return html`<form class="params" onSubmit=${(e) => e.preventDefault()}>
    <h3>Parameters</h3>
    <${RulesBar} phase=${phase} fields=${fields} locked=${locked} />
    ${locked && html`<div class="note note-info">This phase is locked: reopen it to edit.</div>`}
    ${main.map(render)}
    ${adv.length > 0 && html`<button type="button" class="link" aria-expanded=${state.showAdvanced}
      onClick=${() => update({ showAdvanced: !state.showAdvanced })}>${state.showAdvanced ? 'Hide' : 'Show'} advanced (${adv.length})</button>`}
    ${state.showAdvanced && adv.map(render)}
  </form>`;
}
