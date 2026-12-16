// End-to-end run of the real chain through the browser against the REAL cellStudio server:
//   CELLTOOLS_BIN_DIR=... cellStudio --input <h5> --outdir <empty dir> --port 8791 --no-browser
//   node e2e_real.mjs http://127.0.0.1:8791 <shots-dir>
// Assertions read the numbers the server reports (nothing is hard-coded).
import assert from 'node:assert/strict';
import { launch } from './cdp.mjs';
import { markersScenario } from './markers_scenario.mjs';

const base = process.argv[2] || 'http://127.0.0.1:8791';
const shots = process.argv[3];
const b = await launch({ port: 9555, height: 1500 });
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const shot = async (n) => shots && (await b.shot(`${shots}/${n}.png`));
const wfj = () => b.eval(`fetch('/api/workflow').then((r) => r.json())`);
const setField = (id, v) => b.eval(`(() => { const el = document.getElementById(${JSON.stringify(id)}); el.value = ${JSON.stringify(v)}; el.dispatchEvent(new Event('change', { bubbles: true })); })()`);
const go = async (h, title) => { await b.eval(`location.hash = ${JSON.stringify(h)}`); await b.waitFor(`document.querySelector('.phase-head h2') && document.querySelector('.phase-head h2').textContent === ${JSON.stringify(title)}`); await sleep(300); };
const jobDone = async (ms = 180000) => { await sleep(300); await b.waitFor(`document.querySelector('.log header .chip') && document.querySelector('.log header .chip').textContent !== 'running'`, ms); await sleep(800); return b.eval(`document.querySelector('.log header .chip').textContent`); };
const run = async (what) => { await b.eval(`document.querySelector('.phase-head button.primary').click()`); const st = await jobDone(); assert.equal(st, 'done', what + ': job ' + st + ' ' + (await b.eval(`document.querySelector('.log pre').textContent.slice(-400)`))); await sleep(500); };
let ok = 0;
const check = (name, cond) => { assert.ok(cond, name); ok++; console.log('ok  ' + name); };
try {
  await b.goto(base + '/#input');
  await b.waitFor(`document.querySelector('.card')`);
  await shot('00-input-before');
  await b.click('Take fingerprint');
  await b.waitFor(`document.querySelector('.hash')`);
  await jobDone();
  check('fingerprint taken', (await wfj()).settings.input_sha256.length === 64);
  await shot('01-input');

  await go('qc', 'QC');
  check('before the first run qc asks for it and mentions mt-', await b.eval(`document.querySelector('.empty').textContent.includes('mt-')`));
  // "Use auto rules everywhere": edits the forms (opt-in rules only), starts nothing
  const everywhere = 'Use auto rules everywhere (opt-in, not the defaults)';
  await b.click(everywhere);
  await sleep(900);
  let w = await wfj();
  check('auto rules everywhere: qc.min_genes, features.select_pcs + use_pcs together, graph.n_neighbors',
    w.parameters.qc.min_genes === 'auto' && w.parameters.features.select_pcs === 'asymptote' && w.parameters.features.use_pcs === 'auto-asymptote' && w.parameters.graph.n_neighbors === 'auto');
  check('diagnostic rules and fields without a rule are untouched (cluster.resolution, qc.max_pct_mt)', w.parameters.cluster.resolution === 1 && w.parameters.qc.max_pct_mt === 20);
  check('nothing was run', Object.keys(w.runs).length === 0 && w.running_job === null);
  check('the header says what changed', await b.eval(`document.querySelector('.top .note').textContent.includes('changed: qc: min_genes 200 -> auto')`));
  await b.click('Reset to defaults');
  await sleep(900);
  w = await wfj();
  check('Reset to defaults on qc puts min_genes back to 200 (and says so)', w.parameters.qc.min_genes === 200 && w.parameters.features.select_pcs === 'asymptote'
    && await b.eval(`document.querySelector('.phase-head .note').textContent.includes('changed: min_genes auto -> 200')`));
  await b.click('Use auto rules');
  await sleep(900);
  check('Use auto rules on qc sets min_genes to auto', (await wfj()).parameters.qc.min_genes === 'auto' && await b.eval(`document.querySelector('.phase-head .note').textContent === 'changed: min_genes 200 -> auto'`));
  check('the button says what it is (opt-in, not the defaults)', await b.eval(`[...document.querySelectorAll('button')].find((x) => x.textContent === 'Use auto rules').title.includes('opt-in rules, not the defaults')`));
  await setField('f-qc-mt_prefix', 'mt-');
  await sleep(700);
  check('mt_prefix reached the server', (await wfj()).parameters.qc.mt_prefix === 'mt-');
  await run('qc');
  await b.waitFor(`document.querySelector('.hist-grid canvas')`);
  await sleep(800);
  w = await wfj();
  const qcd = w.tool_decisions.qc;
  const kept = () => b.eval(`Number(document.querySelector('.counter .big').textContent.replace(/[^0-9]/g, ''))`);
  check(`counter = server cells_pass (${qcd.counts.cells_pass} of ${qcd.counts.cells_in})`, (await kept()) === qcd.counts.cells_pass);
  check('no "no gene matches" warning with mt-', !(w.warnings.qc || []).length && !(await b.eval(`document.body.textContent.includes('no gene matches')`)));
  check('last run line from decisions.json shows failed_by', await b.eval(`document.querySelector('.counter').textContent.includes('last run')`));
  await shot('02-qc');
  // suggested thresholds (dashed): client-side MAD bounds; "use" sets the field to auto, the server resolves the same numbers
  const sg = await b.eval(`Object.assign({}, ...[...document.querySelectorAll('.hist-grid canvas')].map((c) => JSON.parse(c.dataset.suggest || '{}')))`);
  const mito = await b.eval(`document.querySelector('.mito-note').textContent`);
  check('suggestions for the four count gates, none for pct_mt: ' + JSON.stringify(sg), Object.keys(sg).sort().join() === 'max_counts,max_genes,min_counts,min_genes' && /95% of cells are below/.test(mito));
  check('legend explains the dashed line', await b.eval(`document.querySelector('.legend-line').textContent.includes('dashed green line')`));
  await shot('02b-qc-suggestions');
  for (let i = 0; i < 3; i++) await b.click('.chip-suggest:not([disabled])');
  await sleep(900);
  w = await wfj();
  check('"use" sets max_genes, min_counts, max_counts to auto, not to the number', ['max_genes', 'min_counts', 'max_counts'].every((f) => w.parameters.qc[f] === 'auto'));
  await run('qc suggestions');
  w = await wfj();
  const res = w.runs.qc.resolved;
  for (const f of ['min_genes', 'max_genes', 'min_counts', 'max_counts']) check(`client suggestion = server auto for ${f}: ${sg[f].toFixed(3)} vs ${res[f].toFixed(3)}`, Math.abs(sg[f] - res[f]) < 1e-6 * Math.max(1, res[f]));
  await sleep(500);
  // drag a line, the form follows, run again, the server applied it
  const [cx, cy] = await b.eval(`(() => { const r = document.querySelectorAll('.hist-grid canvas')[1].getBoundingClientRect(); return [r.x, r.y]; })()`);
  const l = JSON.parse(await b.eval(`document.querySelectorAll('.hist-grid canvas')[1].dataset.lines`)).find((x) => x.field === 'min_genes');
  await b.drag(cx + l.px, cy + 60, cx + l.px + 30, cy + 60);
  await sleep(900);
  w = await wfj();
  const mg = w.parameters.qc.min_genes;
  check('dragged min_genes is on the server: ' + mg, typeof mg === 'number' && mg > 200);
  const draggedKept = await kept();
  await run('qc 2');
  w = await wfj();
  check(`the server's QC run agrees with the live counter (${draggedKept})`, w.tool_decisions.qc.counts.cells_pass === draggedKept && w.tool_decisions.qc.diagnostics.thresholds.min_genes === mg);
  // QC view: all cells on a UMAP, coloured by the gates; a drag recolours it without a new layout
  await b.click('Show removed cells on a UMAP');
  assert.equal(await jobDone(900000), 'done', 'qc layout job: ' + (await b.eval(`document.querySelector('.log pre').textContent.slice(-400)`)));
  const card = `[...document.querySelectorAll('.plotbox')].find((p) => p.textContent.includes('Removed cells on a UMAP'))`;
  await b.waitFor(`(${card}) && (${card}).querySelector('canvas')`, 60000);
  const removedNow = () => b.eval(`Number(/([0-9,.]+) are removed/.exec((${card}).textContent)[1].replace(/[^0-9]/g, ''))`);
  const nCells = w.tool_decisions.qc.counts.cells_in;
  const r1 = await removedNow();
  check(`QC view removed count matches the server's QC run: ${r1}`, r1 === nCells - w.tool_decisions.qc.counts.cells_pass);
  const finished1 = (await wfj()).qc_view.finished;
  await sleep(500); await shot('03a-qc-view');
  const [cx2, cy2] = await b.eval(`(() => { const c = document.querySelectorAll('.hist-grid canvas')[1]; c.scrollIntoView({ block: 'center' }); const r = c.getBoundingClientRect(); return [r.x, r.y]; })()`);
  await sleep(300);
  const l2 = JSON.parse(await b.eval(`document.querySelectorAll('.hist-grid canvas')[1].dataset.lines`)).find((x) => x.field === 'min_genes');
  await b.drag(cx2 + l2.px, cy2 + 60, cx2 + l2.px + 8, cy2 + 60);
  await sleep(900);
  const r2 = await removedNow();
  check(`dragging a gate recolours the layout at once: ${r1} -> ${r2} removed`, r2 > r1 && r2 < nCells);
  const w2 = await wfj();
  check('no new layout job for a drag', w2.running_job === null && w2.qc_view.finished === finished1);
  await sleep(500); await shot('03b-qc-view-dragged');
  await run('qc 3');
  w = await wfj();
  check('after Run the server agrees with the recoloured layout', w.tool_decisions.qc.counts.cells_in - w.tool_decisions.qc.counts.cells_pass === await removedNow());
  // back to auto: resolved appears
  await b.eval(`document.getElementById('f-qc-min_genes').closest('.field').querySelector('.toggle input').click()`);
  await sleep(600);
  await run('qc auto');
  w = await wfj();
  check('auto min_genes resolved ' + JSON.stringify(w.runs.qc.resolved), typeof w.runs.qc.resolved.min_genes === 'number');
  check('resolved value and rule shown next to the auto', await b.eval(`document.querySelector('.resolved') !== null && document.body.textContent.includes('auto rule:')`));
  await sleep(500); await shot('03-qc-auto');
  await b.click('Lock');
  await b.waitFor(`document.querySelector('.phase-head .chip-locked')`);
  check('qc locked', (await wfj()).status.qc === 'locked');
  await b.click(everywhere);
  await sleep(700);
  check('auto rules everywhere skips locked phases and says so', await b.eval(`document.querySelector('.top .note').textContent.includes('Skipped locked: qc')`));
  check('Use auto rules is disabled on a locked phase', await b.eval(`[...document.querySelectorAll('button')].find((x) => x.textContent === 'Use auto rules').disabled`));

  await go('features', 'Features');
  await b.click('Reset to defaults');
  await sleep(800);
  w = await wfj();
  check('Reset to defaults on features: select_pcs asymptote, use_pcs null', w.parameters.features.select_pcs === 'asymptote' && w.parameters.features.use_pcs === null);
  await b.click('Use auto rules');
  await sleep(800);
  w = await wfj();
  check('Use auto rules on features sets use_pcs (select_pcs is already asymptote), and says so',
    await b.eval(`document.querySelector('.phase-head .note').textContent === 'changed: use_pcs off -> auto-asymptote'`));
  await shot('04a-features-auto-rules');
  check('select_pcs and use_pcs set', w.parameters.features.select_pcs === 'asymptote' && w.parameters.features.use_pcs === 'auto-asymptote');
  await run('features');
  await b.waitFor(`document.querySelector('canvas.plot')`);
  await sleep(800);
  w = await wfj();
  const asy = w.tool_decisions.features.diagnostics.n_pcs_asymptote;
  const useLine = JSON.parse(await b.eval(`document.querySelector('canvas.plot').dataset.lines`))[0];
  check(`scree drawn, asymptote ${asy}`, typeof asy === 'number' && !!useLine);
  await shot('04-features');
  await b.click('Lock');
  await b.waitFor(`document.querySelector('.phase-head .chip-locked')`);

  await go('graph', 'Graph');
  await b.click('Reset to defaults');
  await sleep(700);
  check('Reset to defaults on graph: n_neighbors 15', (await wfj()).parameters.graph.n_neighbors === 15);
  await b.click('Use auto rules');
  await sleep(700);
  check('Use auto rules on graph: n_neighbors auto', (await wfj()).parameters.graph.n_neighbors === 'auto');
  await shot('05a-graph-auto-rules');
  await run('graph');
  w = await wfj();
  check('graph resolved use_pcs = asymptote: ' + w.runs.graph.resolved.use_pcs, w.runs.graph.resolved.use_pcs === asy);
  await sleep(600); await shot('05-graph');

  await b.click('Lock');
  await b.waitFor(`document.querySelector('.phase-head .chip-locked')`);

  await go('umap', 'UMAP');
  await run('umap');
  await b.waitFor(`document.querySelector('canvas.plot')`);
  await sleep(800);
  check('umap says only QC-passed cells', await b.eval(`document.querySelector('.plotbox').textContent.includes('only the cells that passed QC')`));
  await shot('06-umap');

  await go('cluster', 'Cluster');
  await b.eval(`document.getElementById('f-cluster-resolution').closest('.field').querySelector('.toggle input').click()`);
  await sleep(700);
  await run('cluster');
  await sleep(600);
  w = await wfj();
  check('cluster auto resolved ' + JSON.stringify(w.runs.cluster.resolved), typeof w.runs.cluster.resolved.resolution === 'number');
  check('sweep table has rows from the auto run', (await b.eval(`document.querySelectorAll('table.grid tbody tr').length`)) > 2);
  // the explore settings are editable inputs, with an estimate
  const setNum = (i, v) => b.eval(`(() => { const el = document.querySelectorAll('.explore-box input')[${i}]; el.value = ${JSON.stringify(String(v))}; el.dispatchEvent(new Event('input', { bubbles: true })); })()`);
  await setNum(2, 0.4); await setNum(3, 3);
  await sleep(900);
  w = await wfj();
  check('explore settings reached the server', w.explore.cluster.resolution_step === 0.4 && w.explore.cluster.seeds === 3);
  const est = await b.eval(`document.querySelector('.explore-box').parentElement.querySelector('p').textContent`);
  check('estimate line: ' + est.slice(0, 50), /5 resolutions x 3 seeds = 15 Leiden runs/.test(est));
  await b.click('Explore resolutions');
  assert.equal(await jobDone(), 'done');
  await sleep(900);
  const aris = await b.eval(`[...document.querySelectorAll('table.grid tbody tr')].map((tr) => tr.children[2].textContent)`);
  check('stability (mean_pairwise_ari) shown in the table after Explore: ' + aris.join(' '), aris.length === 5 && aris.every((x) => /^[01]\.\d\d/.test(x)));
  await shot('07-cluster');
  await b.click('Lock');
  await b.waitFor(`document.querySelectorAll('.phase-head .chip-locked').length > 0`);
  w = await wfj();
  check('cluster locked without locking umap', w.status.cluster === 'locked' && w.status.umap !== 'locked');

  // reopen qc: everything after becomes stale / run needed
  await go('qc', 'QC');
  await b.click('Reopen');
  await b.waitFor(`document.querySelector('.phase-head .chip-open')`);
  w = await wfj();
  check('reopen made later locked phases stale', w.status.features === 'stale' && w.status.cluster === 'stale');
  await b.eval(`location.hash = 'features'`); await sleep(500);
  check('stale chip shown on features', await b.eval(`[...document.querySelectorAll('.phase-head .chip')].some((c) => c.textContent === 'stale')`));
  await shot('08-stale');

  // Save / Load
  const saved = await b.eval(`fetch('/api/workflow/save?fmt=json').then((r) => r.json())`);
  check('save json has the parameters', saved.qc.mt_prefix === 'mt-');
  await b.click('Load');
  await b.waitFor(`document.querySelector('dialog[open]')`);
  const outdir = w.settings.outdir;
  await b.eval(`(() => { const i = document.querySelector('dialog input[type=text]'); i.value = ${JSON.stringify(outdir + '/workflow.yaml')}; i.dispatchEvent(new Event('input', { bubbles: true })); })()`);
  await b.click('dialog button[type=submit]');
  await sleep(1200);
  check('load closed the dialog and kept mt-', !(await b.eval(`document.querySelector('dialog').open`)) && (await wfj()).parameters.qc.mt_prefix === 'mt-');

  // Load a saved file from the browser: the file input reads it, the server gets its content
  const before = await wfj();
  const lockedNow = Object.keys(before.runs).filter((p) => before.status[p] === 'locked');
  const savedText = await b.eval(`fetch('/api/workflow/save?fmt=json').then((r) => r.text())`);
  const pickFile = (text, name) => b.eval(`(() => { const dt = new DataTransfer(); dt.items.add(new File([${JSON.stringify(text)}], ${JSON.stringify(name)}, { type: 'application/json' }));
    const i = document.querySelector('dialog input[type=file]'); i.files = dt.files; i.dispatchEvent(new Event('change', { bubbles: true })); })()`);
  await b.click('Load');
  await b.waitFor(`document.querySelector('dialog[open]')`);
  await pickFile(savedText, 'workflow.json');
  await b.waitFor(`document.querySelector('dialog input[type=text]').disabled`);
  await shot('09-load-file');
  await b.click('dialog button[type=submit]');
  await b.waitFor(`!document.querySelector('dialog').open`);
  w = await wfj();
  check('uploaded file restores the phases and runs as saved', JSON.stringify(w.status) === JSON.stringify(before.status) && Object.keys(w.runs).join() === Object.keys(before.runs).join());
  if (lockedNow.length) {
    // the same file, but one locked phase's store is not where the file says: that run is dropped and the phase is stale
    const gone = lockedNow[0];
    const moved = JSON.parse(savedText);
    moved.runs[gone].output = moved.runs[gone].output + '.missing';
    await b.click('Load');
    await b.waitFor(`document.querySelector('dialog[open]')`);
    await pickFile(JSON.stringify(moved), 'moved.json');
    await b.waitFor(`document.querySelector('dialog input[type=text]').disabled`);
    await b.click('dialog button[type=submit]');
    await b.waitFor(`!document.querySelector('dialog').open`);
    w = await wfj();
    check('upload with a missing store: ' + gone + ' is stale and has no run', w.status[gone] === 'stale' && !(gone in w.runs));
    await shot('10-load-file-stale');
  }
  // a bad file is a message in the dialog, the workflow stays
  await b.click('Load');
  await b.waitFor(`document.querySelector('dialog[open]')`);
  await pickFile('[1, 2, 3]', 'bad.json');
  await b.waitFor(`document.querySelector('dialog input[type=text]').disabled`);
  await b.click('dialog button[type=submit]');
  await b.waitFor(`document.querySelector('dialog .note-error')`);
  check('a bad file shows the server message and keeps the dialog open', await b.eval(`document.querySelector('dialog').open && document.querySelector('dialog .note-error').textContent.includes('uploaded file')`));
  await b.click('dialog button[type=button]');

  // docs: a ? panel links to a document, the side panel renders it
  await go('graph', 'Graph');
  await b.eval(`document.querySelectorAll('button.help[aria-label^="help: "]').forEach((x) => x.click())`);
  await b.waitFor(`document.querySelector('.guide button.doc')`);
  const docName = await b.eval(`document.querySelector('.guide button.doc').textContent`);
  await b.click('.guide button.doc');
  await b.waitFor(`document.querySelector('.docpanel .md h1, .docpanel .md h2')`);
  check('doc link opened the side panel with the rendered file: ' + docName, await b.eval(`document.querySelector('.docpanel header b').textContent === ${JSON.stringify(docName.replace(/^docs\//, ''))} && document.querySelectorAll('.docpanel .md table, .docpanel .md p').length > 3`));
  await shot('11-doc-panel');
  await b.eval(`window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape' }))`);
  await b.waitFor(`!document.querySelector('.docpanel')`);
  check('Escape closes the doc panel', true);
  await go('qc', 'QC');
  await b.eval(`document.querySelectorAll('button.help[aria-label^="help: "]').forEach((x) => x.click())`);
  await b.waitFor(`[...document.querySelectorAll('.guide button.doc')].some((x) => x.textContent.startsWith('README'))`);
  await b.eval(`[...document.querySelectorAll('.guide button.doc')].find((x) => x.textContent.startsWith('README')).click()`);
  await b.waitFor(`document.querySelector('.docpanel .md tr.focus-row')`);
  check('README doc link scrolls to and highlights the tool row', await b.eval(`document.querySelector('.docpanel header b').textContent === 'README.md'`));
  await b.click('.docpanel header button:last-child');
  const trav = await b.eval(`Promise.all(['/docs/../pyproject.toml', '/docs/%2e%2e/pyproject.toml', '/docs/cellstudio/%2e%2e/%2e%2e/setup.py', '/docs/setup.py'].map((u) => fetch(u).then((r) => r.status)))`);
  check('path traversal in /docs/ is 404: ' + trav.join(' '), trav.every((s) => s === 404));

  // cancel from any screen with Ctrl+.: start a UMAP-free long job (cluster sweep) and cancel it from another screen
  await go('cluster', 'Cluster');
  await setNum(3, 4); await sleep(900);   // other settings than the cached sweep above
  await b.click('Explore resolutions');
  await b.waitFor(`document.querySelector('.log header .chip') && document.querySelector('.log header .chip').textContent === 'running'`);
  await go('qc', 'QC');
  check('Cancel job button is on every screen while a job runs', await b.eval(`[...document.querySelectorAll('button.danger')].some((x) => x.textContent === 'Cancel job')`));
  await b.eval(`window.dispatchEvent(new KeyboardEvent('keydown', { key: '.', ctrlKey: true }))`);
  await b.waitFor(`document.querySelector('.log header .chip') && document.querySelector('.log header .chip').textContent !== 'running'`, 30000);
  check('Ctrl+. cancelled the job', (await wfj()).running_job === null && await b.eval(`document.querySelector('.log header .chip').textContent === 'cancelled'`));
  await shot('12-cancelled');
  const h = await b.eval(`[document.documentElement.scrollWidth, innerWidth]`);
  check('no horizontal scroll at 1024', h[0] <= h[1]);
  check('no console errors', !b.logs.some((x) => /EXCEPTION|rror/.test(x)));
  // REAL-SERVER MARKERS SECTION: needs the markers backend (CellMarkersTool + MarkersBackend). Until it lands,
  // this fails at the first upstream run that the server does not know. Remove this note once it passes.
  await markersScenario({ b, base, shot, check, sleep });
  console.log(`${ok} checks passed`);
} catch (e) {
  console.error('FAIL', e.message, b.logs.slice(-5));
  await shot('fail');
  process.exitCode = 1;
} finally { await b.close(); }
