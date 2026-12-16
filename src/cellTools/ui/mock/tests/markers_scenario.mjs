// Markers screen scenario, shared by e2e.mjs (mock) and e2e_real.mjs (real server, needs the markers backend).
// Expects the page to be open on the same server as `base`. Uses the caller's cdp `b`, `shot`, `check`, `sleep`; `mock` enables the mock-only metadata checks.
export async function markersScenario({ b, base, shot, check, sleep, mock = false }) {
  const wf = () => b.eval(`fetch('/api/workflow').then((r) => r.json())`);
  const api = (p) => b.eval(`fetch('/api/${p}').then((r) => r.ok ? r.json() : Promise.reject(r.status))`);

  // Upstream runs must exist; run the chain through the API if they do not (each run is a job).
  for (const p of ['qc', 'features', 'graph', 'cluster', 'markers']) {
    if ((await wf()).runs[p]) continue;
    await b.eval(`fetch('/api/phases/${p}/run', { method: 'POST' }).then((r) => r.status)`);
    for (let i = 0; i < 600 && !(await wf()).runs[p]; i++) await sleep(500);
    check(`upstream ${p} run finished`, !!(await wf()).runs[p]);
  }
  // The page state predates the runs just made: reload so the screen reads the new workflow.
  await b.eval(`location.reload()`);
  await sleep(1500);
  await b.eval(`location.hash = 'markers'`);
  await b.waitFor(`document.querySelector('.phase-head h2') && document.querySelector('.phase-head h2').textContent === 'Markers'`);
  await b.waitFor(`document.querySelectorAll('canvas.plot').length === 2 && document.querySelector('.contrast')`, 30000);   // the real dot plot takes about 1 s
  await sleep(300);

  const t = await b.eval(`document.querySelector('.caveat') ? document.querySelector('.caveat').textContent : ''`);
  check('p-value caveat shown above the table', t.includes('p-value caveat'));
  check('p_adj header names the method', await b.eval(`[...document.querySelectorAll('th button')].some((x) => /p_adj \\((BH|Holm)\\)/.test(x.textContent))`));
  check('volcano and dot plot drawn', (await b.eval(`document.querySelectorAll('canvas.plot').length`)) === 2);
  check('contrast cards listed', (await b.eval(`document.querySelectorAll('.contrast').length`)) >= 1);

  // Table: the server's total equals the rendered row count, and filters reach the server.
  const all = await api('data/markers/table?limit=500');
  const shownRows = await b.eval(`document.querySelectorAll('table.grid tbody tr').length`);
  check('table shows the server rows for the contrast', shownRows === Math.min(all.total, 100));
  await b.eval(`document.querySelector('.filters input[type=checkbox]').click()`);
  await sleep(400);
  const tested = await b.eval(`document.querySelector('.filters input[type=checkbox]').checked`);
  check('tested-only filter toggles', tested === true);
  await b.eval(`document.querySelector('.filters input[type=checkbox]').click()`);
  await sleep(300);

  // Sort by p: first click ascending, second click descending.
  await b.eval(`[...document.querySelectorAll('th button')].find((x) => x.textContent.startsWith('p_adj')).click()`);
  await sleep(300);
  const sorted = await b.eval(`[...document.querySelectorAll('th')].find((h) => h.textContent.startsWith('p_adj')).getAttribute('aria-sort')`);
  check('sort by p_adj sets aria-sort ascending', sorted === 'ascending');

  // Contrasts: "every cluster vs rest" sets the empty list (the default form).
  await b.click('every cluster vs rest');
  await sleep(400);
  check('every cluster vs rest keeps the form on the default', (await wf()).parameters.markers.contrasts.length === 0);

  if (mock) {
    // Metadata: a missing file is refused (422) and the error is shown; a good path lists its columns and groups.
    const setMeta = (v) => b.eval(`(() => { const i = document.getElementById('mk-meta'); const s = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set; s.call(i, ${JSON.stringify(v)}); i.dispatchEvent(new Event('input', { bubbles: true })); })()`);
    await setMeta('meta/missing.tsv');
    await b.click('.filters button');
    await b.waitFor(`document.querySelector('.note-error[role="alert"]')`);
    check('missing metadata file is refused with an error note', /file not found/.test(await b.eval(`document.querySelector('.note-error[role="alert"]').textContent`)));
    await setMeta('meta/cells.tsv');
    await b.click('.filters button');
    await b.waitFor(`document.querySelector('#mk-groupby option[value="sample"]')`);
    check('groupby lists metadata columns; the unusable one is disabled with a reason', await b.eval(`(() => { const o = document.querySelector('#mk-groupby option[value="well"]'); return !!o && o.disabled && /at most/.test(o.title); })()`));
    // Switch the groupby to condition: its groups show as chips, and the table keeps the store's rows.
    await b.eval(`(() => { const s = document.getElementById('mk-groupby'); s.value = 'condition'; s.dispatchEvent(new Event('change', { bubbles: true })); })()`);
    await b.waitFor(`[...document.querySelectorAll('.chips li')].some((li) => /ctrl/.test(li.textContent))`);
    check('groupby switch shows the groups of the chosen column', (await wf()).parameters.markers.groupby === 'condition');
    // A contrast scoped to one sample: the label carries the rule, the table gets a within column.
    await b.click('add contrast');
    await b.waitFor(`document.querySelector('.contrast')`);
    await b.eval(`(() => { const s = document.querySelector('.contrast .within select'); s.value = 'sample'; s.dispatchEvent(new Event('change', { bubbles: true })); })()`);
    await b.waitFor(`document.querySelector('.contrast .within .cset-ids')`);
    await b.click('.contrast .within .cset-ids input[type="checkbox"]');
    await sleep(400);
    const w = (await wf()).parameters.markers.contrasts.at(-1).within;
    check('Only inside stores column and ids', w && w.column === 'sample' && w.ids.length === 1);
    check('contrast label gets the in col=ids rule', await b.eval(`[...document.querySelectorAll('.contrast .ctitle')].some((x) => / in sample=S\\d/.test(x.textContent))`));
    check('table has a within column as its last header', await b.eval(`(() => { const h = document.querySelectorAll('thead th'); return h.length > 0 && /within/.test(h[h.length - 1].textContent); })()`));
    await b.click('every cluster vs rest');
    await sleep(400);
    await b.eval(`(() => { const s = document.getElementById('mk-groupby'); s.value = 'leiden'; s.dispatchEvent(new Event('change', { bubbles: true })); })()`);
    await sleep(400);
  }

  await shot('markers');
  check('no console errors on the markers screen', !b.logs.some((l) => /EXCEPTION/i.test(l)));
  check('no horizontal page overflow on the markers screen', !(await b.eval(`document.documentElement.scrollWidth > document.documentElement.clientWidth`)));
  return base;
}
