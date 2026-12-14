// Turns the JSON schema of one workflow field into a description the form can render.

/** The schema (pydantic JSON schema of Workflow) -> {phase: {title, fields: [{name, spec}]}}. */
export function phaseFields(schema, phase) {
  const ref = schema.properties[phase].$ref.split('/').pop();
  const props = schema.$defs[ref].properties;
  return Object.entries(props).map(([name, spec]) => ({ name, spec }));
}

/**
 * kind: 'bool' | 'enum' | 'number' | 'numenum' | 'text'
 *  auto:      `auto` is a legal value (rendered as a toggle next to the number box)
 *  nullable:  null is a legal value (empty box / "(none)")
 *  options:   enum values (without `auto` when auto is a toggle)
 *  integer:   only whole numbers
 */
export function describeField(spec) {
  const variants = spec.anyOf || [spec];
  const types = new Set(variants.map((v) => v.type).filter(Boolean));
  const consts = variants.filter((v) => 'const' in v).map((v) => v.const);
  const enums = variants.flatMap((v) => v.enum || []);
  const hasNumber = types.has('number') || types.has('integer');
  const auto = consts.includes('auto');
  const nullable = types.has('null');
  const options = [...enums, ...consts.filter((c) => c !== 'auto')];
  const integer = types.has('integer') && !types.has('number');
  const d = { auto, nullable, options, integer, kind: 'text' };
  if (types.has('boolean')) d.kind = 'bool';
  else if (hasNumber && options.length) d.kind = 'numenum';
  else if (hasNumber) d.kind = 'number';
  else if (options.length || (auto && !types.has('string'))) d.kind = 'enum';
  else if (types.has('string') && !options.length) d.kind = 'text';
  // a string field with only {"const": "auto"} plus a plain string is free text
  if (d.kind === 'enum' && auto && !options.length) { d.kind = 'text'; }
  return d;
}

/** Text of a value for the log/notes. */
export const show = (v) => (v === null || v === undefined ? 'off' : typeof v === 'number' ? String(+v.toPrecision(6)) : String(v));

/** "min_genes" -> "min genes". */
export const label = (name) => name.replace(/_/g, ' ');

/** The value `auto` resolved to in the last run, if any (cross-phase fields live in their tool's phase). */
export function resolvedOf(wf, phase, name, spec) {
  const run = wf.runs[spec.tool_phase || phase];
  return run && name in run.resolved ? run.resolved[name] : undefined;
}
