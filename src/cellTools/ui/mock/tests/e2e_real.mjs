// End-to-end run of the real chain through the browser against the REAL cellStudio server:
//   CELLTOOLS_BIN_DIR=... cellStudio --input <h5> --outdir <empty dir> --port 8791 --no-browser
//   node e2e_real.mjs http://127.0.0.1:8791 <shots-dir>
// Assertions read the numbers the server reports (nothing is hard-coded).
import assert from 'node:assert/strict';
import { launch } from './cdp.mjs';

const base = process.argv[2] || 'http://127.0.0.1:8791';
const shots = process.argv[3];
const b = await launch({ port: 9555, height: 1500 });
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
const shot = async (n) => shots && (await b.shot(`${shots}/${n}.png`));
const wfj = () => b.eval(`fetch('/api/workflow').then((r) => r.json())`);
const setField = (id, v) => b.eval(`(() => { const el = document.getElementById(${JSON.stringify(id)}); el.value = ${JSON.stringify(v)}; el.dispatchEvent(new Event('change', { bubbles: true })); })()`);
const go = async (h, title) => { await b.eval(`location.hash = ${JSON.stringify(h)}`); await b.waitFor(`document.querySelector('.phase-head h2') && document.querySelector('.phase-head h2').textContent === ${JSON.stringify(title)}`); await sleep(300); };
const jobDone = async (ms = 180000) => { await sleep(300); await b.waitFor(`document.querySelector('.log header .chip') && document.querySelector('.log header .chip').textContent !== 'running'`, ms); await sleep(800); return b.eval(`document.querySelector('.log header .chip').textContent`); };
const run = async (what) => { await b.click('Run'); const st = await jobDone(); assert.equal(st, 'done', what + ': job ' + st + ' ' + (await b.eval(`document.querySelector('.log pre').textContent.slice(-400)`))); await sleep(500); };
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
  await setField('f-qc-mt_prefix', 'mt-');
  await sleep(700);
  check('mt_prefix reached the server', (await wfj()).parameters.qc.mt_prefix === 'mt-');
  await run('qc');
  await b.waitFor(`document.querySelector('.hist-grid canvas')`);
  await sleep(800);
  let w = await wfj();
  const qcd = w.tool_decisions.qc;
  const kept = () => b.eval(`Number(document.querySelector('.counter .big').textContent.replace(/[^0-9]/g, ''))`);
  check(`counter = server cells_pass (${qcd.counts.cells_pass} of ${qcd.counts.cells_in})`, (await kept()) === qcd.counts.cells_pass);
  check('no "no gene matches" warning with mt-', !(w.warnings.qc || []).length && !(await b.eval(`document.body.textContent.includes('no gene matches')`)));
  check('last run line from decisions.json shows failed_by', await b.eval(`document.querySelector('.counter').textContent.includes('last run')`));
  await shot('02-qc');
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

  await go('features', 'Features');
  await setField('f-features-select_pcs', 'asymptote');
  await sleep(500);
  await setField('f-features-use_pcs', 'auto-asymptote');
  await sleep(800);
  w = await wfj();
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
  await b.click('Explore resolutions');
  assert.equal(await jobDone(), 'done');
  await sleep(600);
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
  const h = await b.eval(`[document.documentElement.scrollWidth, innerWidth]`);
  check('no horizontal scroll at 1024', h[0] <= h[1]);
  check('no console errors', !b.logs.some((x) => /EXCEPTION|rror/.test(x)));
  console.log(`${ok} checks passed`);
} catch (e) {
  console.error('FAIL', e.message, b.logs.slice(-5));
  await shot('fail');
  process.exitCode = 1;
} finally { await b.close(); }
