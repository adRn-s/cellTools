// Graph screen: what the neighbour graph was built with (no plot of its own).
import { html } from '../vendor.js';
import { state } from '../store.js';
import { api } from '../api.js';
import { useData, Empty } from '../ui.js';

export function GraphScreen({ phase, spectral = false } = {}) {
  const has = !!state.wf.runs[phase];
  const dec = { data: state.wf.tool_decisions[phase] };
  if (!has) return html`<${Empty}><h3>Run the graph</h3>${spectral ? html`<p>The nearest-neighbour graph uses the spectral components of the features phase.</p>` : html`<p>The nearest-neighbour graph uses the PCs chosen on the scree of the features phase (<code>features.use_pcs</code>: ${String(state.wf.parameters.features.use_pcs ?? 'all')}).</p>`}</${Empty}>`;
  if (!dec.data) return html`<${Empty}>The graph was built, but its decisions.json is missing.</${Empty}>`;
  const d = dec.data;
  return html`<section class="plotbox"><header><b>Graph</b></header>
    <dl class="facts"><dt>cells</dt><dd>${d.counts.cells.toLocaleString()}</dd>
      <dt>neighbours k</dt><dd>${d.diagnostics.k}</dd><dt>PCs used</dt><dd>${d.diagnostics.n_dims}</dd><dt>method</dt><dd>${d.diagnostics.method}</dd></dl></section>`;
}
