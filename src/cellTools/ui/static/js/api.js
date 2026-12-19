// Thin client of the cellStudio API (contract section 3).
import { decodeColumns } from './lib/columns.js';

export class ApiError extends Error {
  constructor(status, detail) { super(detail); this.status = status; }
}

function detailText(d) {
  if (typeof d === 'string') return d;
  if (Array.isArray(d)) return d.map((e) => (e.loc ? e.loc.slice(1).join('.') + ': ' : '') + (e.msg || JSON.stringify(e))).join('; ');
  return JSON.stringify(d);
}

async function call(method, url, body) {
  const r = await fetch(url, { method, headers: body ? { 'Content-Type': 'application/json' } : {}, body: body ? JSON.stringify(body) : undefined });
  if (!r.ok) {
    let d = r.statusText;
    try { d = detailText((await r.json()).detail ?? d); } catch { /* not JSON */ }
    throw new ApiError(r.status, d);
  }
  return r;
}
const json = async (m, u, b) => (await call(m, u, b)).json();
const text = async (m, u, b) => (await call(m, u, b)).text();

export const api = {
  session: () => json('GET', '/api/session'),
  examples: () => json('GET', '/api/examples'),
  downloadExample: (id) => json('POST', `/api/examples/${id}/download`),
  startSession: (body) => json('POST', '/api/session', body),
  schema: () => json('GET', '/api/schema'),
  workflow: () => json('GET', '/api/workflow'),
  setParams: (phase, values) => json('PUT', '/api/workflow/params', { phase, values }),
  /** ``source``: {path} of a file on the server, or {content, format} of a file the browser read. */
  load: (source, input, outdir) => json('POST', '/api/workflow/load', { ...source, ...(input ? { input } : {}), ...(outdir ? { outdir } : {}) }),
  doc: (rel) => text('GET', `/docs/${rel}`),
  fingerprint: () => json('POST', '/api/input/fingerprint'),
  run: (phase) => json('POST', `/api/phases/${phase}/run`),
  explore: (phase) => json('POST', `/api/phases/${phase}/explore`),
  lock: (phase) => json('POST', `/api/phases/${phase}/lock`),
  reopen: (phase) => json('POST', `/api/phases/${phase}/reopen`),
  clearCache: () => json('POST', '/api/cache/clear'),
  phaseLog: (phase) => text('GET', `/api/phases/${phase}/log`),
  job: (id) => json('GET', `/api/jobs/${id}`),
  cancel: (id) => json('POST', `/api/jobs/${id}/cancel`),
  data: (phase, name) => json('GET', `/api/data/${phase}/${name}`),
  columns: async (phase, name) => decodeColumns(await (await call('GET', `/api/data/${phase}/${name}`)).arrayBuffer()),
  script: async () => (await call('GET', '/api/export/script')).text(),
  /** Markers routes (contract section 6). ``query``: a URLSearchParams string, '' for none. */
  markersGroups: (groupby) => json('GET', `/api/data/markers/groups${groupby ? `?groupby=${encodeURIComponent(groupby)}` : ''}`),
  markersEngines: () => json('GET', '/api/data/markers/engines'),
  markersTable: (query) => json('GET', `/api/data/markers/table${query ? `?${query}` : ''}`),
  markersVolcano: (contrast) => json('GET', `/api/data/markers/volcano${contrast ? `?contrast=${encodeURIComponent(contrast)}` : ''}`),
  markersDotplot: (top) => json('GET', `/api/data/markers/dotplot?top=${top}`),
  exportMarkersUrl: (fmt, contrast) => `/api/export/markers?fmt=${fmt}${contrast ? `&contrast=${encodeURIComponent(contrast)}` : ''}`,
  saveUrl: (fmt) => `/api/workflow/save?fmt=${fmt}`,
  events: (id) => new EventSource(`/api/jobs/${id}/events`),
};
