// One global store: server state (schema, workflow, job) plus what the UI is showing.
import { useReducer, useEffect } from './vendor.js';

const listeners = new Set();
export const state = {
  session: null, schema: null, phases: [], titles: {}, blurbs: {}, statusLabels: {}, wf: null, screen: null,
  job: null,          // {id, phase, kind, state, lines: []}: the running or last job
  notes: {},          // phase -> {kind: 'error'|'info', text} next to the buttons
  dataVersion: 0,     // bumped when new results exist: screens refetch
  showAdvanced: false,
  runBlock: {},       // phase -> why its Run button is disabled (a screen sets it while it has invalid input)
  doc: null,          // the document open in the side panel: {rel, hash?, focus?, prev?}
};

export function update(patch) {
  Object.assign(state, patch);
  listeners.forEach((l) => l());
}

export function useStore() {
  const [, force] = useReducer((x) => x + 1, 0);
  useEffect(() => { listeners.add(force); return () => listeners.delete(force); }, []);
  return state;
}

export function note(phase, kind, text) { update({ notes: { ...state.notes, [phase]: text ? { kind, text } : null } }); }

// Disable a phase's Run button with a reason; null lifts it.
export function blockRun(phase, reason) { update({ runBlock: { ...state.runBlock, [phase]: reason || null } }); }
