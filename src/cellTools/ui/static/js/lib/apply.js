// "Use auto rules" and "Reset to defaults": which fields of a phase change, computed from the schema.
// Pure: the UI sends the result with PUT /api/workflow/params and never starts a run.

const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);

/**
 * fields: [{name, spec}] of one phase (spec = JSON schema of the field, with `default`, `pending`,
 * `recommend.apply`); current: the phase's parameter values; mode: 'auto' | 'defaults'.
 * Returns [{name, from, to, doc?}] for the fields that would change.
 *  - 'auto': every field whose recommendation carries `apply` (the opt-in rules only)
 *  - 'defaults': every field that is not at its schema default
 */
export function computeChanges(fields, current, mode) {
  const out = [];
  for (const { name, spec } of fields) {
    if (spec.pending) continue;
    let to;
    if (mode === 'auto') {
      if (!spec.recommend || !('apply' in spec.recommend)) continue;
      to = spec.recommend.apply;
    } else {
      if (!('default' in spec)) continue;
      to = spec.default;
    }
    if (!same(current[name], to)) out.push({ name, from: current[name], to, doc: spec.recommend && spec.recommend.doc });
  }
  return out;
}

const show = (v) => (v === null || v === undefined ? 'off' : String(v));

/** "changed: min_genes 200 -> auto, select_pcs none -> asymptote" */
export function describeChanges(changes) {
  return changes.length ? 'changed: ' + changes.map((c) => `${c.name} ${show(c.from)} -> ${show(c.to)}`).join(', ') : 'nothing to change';
}

/** The fields an "auto rules" click would set, for the tooltip: "min_genes = auto". */
export function autoRulesOf(fields) {
  return fields.filter((f) => f.spec.recommend && 'apply' in f.spec.recommend && !f.spec.pending)
    .map((f) => ({ name: f.name, apply: f.spec.recommend.apply, doc: f.spec.recommend.doc }));
}

export const OPT_IN_TEXT = 'opt-in rules, not the defaults: the benchmarks did not show them beating the defaults on labelled data';

/** Number of resolutions of a sweep from min to max (inclusive) in steps of `step`. */
export function sweepCount(min, max, step) {
  if (!(step > 0) || !(max >= min)) return 0;
  return Math.floor((max - min) / step + 1e-9) + 1;
}
