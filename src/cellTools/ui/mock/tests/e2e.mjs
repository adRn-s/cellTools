// End-to-end check of the frontend against the mock server (needs chromium and a running mock):
//   python -m cellTools.ui.mock --port 8777 --speed 20 &
//   node e2e.mjs http://127.0.0.1:8777 [shots-dir]
import assert from 'node:assert/strict';
import { launch } from './cdp.mjs';
import { markersScenario } from './markers_scenario.mjs';

const base = process.argv[2] || 'http://127.0.0.1:8777';
const shots = process.argv[3];
const b = await launch();
const shot = async (n) => shots && (await b.shot(`${shots}/${n}.png`));
const lines = (sel) => b.eval(`JSON.parse(document.querySelectorAll(${JSON.stringify(sel)})[0].dataset.lines)`);
const rect = (sel, i = 0) => b.eval(`(() => { const r = document.querySelectorAll(${JSON.stringify(sel)})[${i}].getBoundingClientRect(); return [r.x, r.y]; })()`);
const field = (id) => b.eval(`document.getElementById(${JSON.stringify(id)}).value`);
let ok = 0;
const check = (name, cond) => { assert.ok(cond, name); ok++; console.log('ok  ' + name); };
try {
  await b.goto(base + '/#input');
  await b.waitFor(`document.querySelector('.card')`);
  check('input card says what the fingerprint is for', await b.eval(`document.querySelector('.card').textContent.includes('fingerprint of the file contents to keep reproducibility')`));
  await b.click('Take fingerprint');
  await b.waitFor(`document.querySelector('.hash')`);
  check('fingerprint shown after the job', true);

  await b.eval(`location.hash = 'qc'`);
  await b.waitFor(`document.querySelector('.empty h3')`);
  check('qc before the first run asks for a run', await b.eval(`document.querySelector('.empty h3').textContent.includes('Run QC once')`));
  await b.click('Run');
  await b.waitFor(`document.querySelector('.log pre') && document.querySelector('.log pre').textContent.includes('cellQC-rna: done')`);
  await b.waitFor(`document.querySelector('.hist-grid canvas')`);
  await new Promise((r) => setTimeout(r, 400));
  check('log lines streamed over SSE', await b.eval(`document.querySelector('.log pre').textContent.split('\\n').length > 10`));
  const counter = () => b.eval(`document.querySelector('.counter .big').textContent.replace(/[^0-9]/g, '')`);
  const kept0 = Number(await counter());
  check('live counter starts at the cells passing the form thresholds (11043 of 11769)', kept0 === 11043);
  await shot('qc-1');

  // drag the min_genes line right: the form field follows and fewer cells are kept
  const [cx, cy] = await rect('.hist-grid canvas', 1);
  const l = (await lines('.hist-grid section:nth-child(2) canvas')).find((x) => x.field === 'min_genes');
  await b.drag(cx + l.px, cy + 60, cx + l.px + 40, cy + 60);
  await new Promise((r) => setTimeout(r, 300));
  const mg = Number(await field('f-qc-min_genes'));
  check('dragging min_genes line wrote the form field (' + mg + ')', mg > 200);
  check('counter dropped (' + (await counter()) + ')', Number(await counter()) < kept0);
  await new Promise((r) => setTimeout(r, 600));
  const wfv = await b.eval(`fetch('/api/workflow').then((r) => r.json()).then((w) => w.parameters.qc.min_genes)`);
  check('the edit reached the server, no run was started', wfv === mg && (await b.eval(`document.querySelector('.log .log-head .chip').textContent`)) === 'done');
  check('run needed chip appears', await b.eval(`[...document.querySelectorAll('.phase-head .chip')].some((c) => c.textContent === 'run needed')`));
  await shot('qc-2');

  // add a max_counts gate from its chip, then run: pass_qc follows
  await b.click('+ max_counts');
  await new Promise((r) => setTimeout(r, 300));
  check('+ chip created a gate', (await field('f-qc-max_counts')) !== '');
  await b.click('Run');
  await b.waitFor(`document.querySelector('.log .log-head .chip').textContent === 'running' || true`);
  await b.waitFor(`document.querySelector('.log pre').textContent.endsWith('done')`, 15000);
  await new Promise((r) => setTimeout(r, 500));
  const dec = await b.eval(`fetch('/api/data/qc/decisions').then((r) => r.json())`);
  check('server applied the dragged thresholds', dec.diagnostics.thresholds.min_genes === mg && dec.counts.cells_pass === Number(await counter()));
  // auto: toggle min_genes to auto, run, resolved value appears next to it
  await b.click('#f-qc-min_genes');
  await b.eval(`document.querySelector('#f-qc-min_genes').closest('.field').querySelector('.toggle input').click()`);
  await new Promise((r) => setTimeout(r, 300));
  await b.click('Run');
  await b.waitFor(`document.querySelector('.log pre').textContent.endsWith('done') && document.querySelector('.resolved')`, 15000);
  check('resolved auto value shown next to the toggle', await b.eval(`document.querySelector('.resolved').textContent.includes('→')`));
  await shot('qc-3');

  // lock rules: features cannot lock before qc
  await b.eval(`location.hash = 'features'`);
  await b.waitFor(`document.querySelector('.phase-head h2').textContent === 'Features'`);
  await b.click('Lock');
  await b.waitFor(`document.querySelector('.note-error')`);
  check('409 reason shown: ' + (await b.eval(`document.querySelector('.note-error').textContent`)), (await b.eval(`document.querySelector('.note-error').textContent`)).includes('lock'));
  await b.eval(`location.hash = 'qc'`);
  await b.waitFor(`document.querySelector('.phase-head h2').textContent === 'QC'`);
  await b.click('Lock');
  await b.waitFor(`document.querySelector('.phase-head .chip-locked')`);
  check('qc locked; fields disabled', await b.eval(`document.getElementById('f-qc-min_genes').disabled`));
  check('no console errors', !b.logs.some((l) => /EXCEPTION|error/i.test(l)));
  await markersScenario({ b, base, shot, check, sleep: (ms) => new Promise((r) => setTimeout(r, ms)), mock: true });
  console.log(`${ok} checks passed`);
} catch (e) {
  console.error('FAIL', e.message, b.logs.slice(-5));
  await shot('fail');
  process.exitCode = 1;
} finally { await b.close(); }
