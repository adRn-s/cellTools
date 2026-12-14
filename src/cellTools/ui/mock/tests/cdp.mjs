// A minimal Chrome DevTools Protocol driver (Node 22+, no dependencies) for the e2e checks.
import { spawn } from 'node:child_process';
import { mkdtempSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

export async function launch({ width = 1024, height = 1400, port = 9333, scheme = 'light' } = {}) {
  const dir = mkdtempSync(join(tmpdir(), 'cs-chrome-'));
  const proc = spawn(process.env.CHROME || 'chromium-browser', ['--headless=new', '--no-sandbox', '--disable-gpu', `--user-data-dir=${dir}`,
    `--remote-debugging-port=${port}`, `--window-size=${width},${height}`, 'about:blank'], { stdio: 'ignore' });
  let page;
  for (let i = 0; i < 50 && !page; i++) {
    await new Promise((r) => setTimeout(r, 200));
    try { page = (await (await fetch(`http://127.0.0.1:${port}/json`)).json()).find((t) => t.type === 'page'); } catch { /* not up yet */ }
  }
  if (!page) throw new Error('chromium did not start');
  const ws = new WebSocket(page.webSocketDebuggerUrl);
  await new Promise((r) => (ws.onopen = r));
  let id = 0;
  const pending = new Map(), logs = [];
  ws.onmessage = (m) => {
    const d = JSON.parse(m.data);
    if (d.id && pending.has(d.id)) { const { res, rej } = pending.get(d.id); pending.delete(d.id); d.error ? rej(new Error(JSON.stringify(d.error))) : res(d.result); }
    else if (d.method === 'Runtime.consoleAPICalled') logs.push(d.params.args.map((a) => a.value ?? a.description).join(' '));
    else if (d.method === 'Runtime.exceptionThrown') logs.push('EXCEPTION ' + JSON.stringify(d.params.exceptionDetails.exception?.description || d.params.exceptionDetails.text));
  };
  const send = (method, params = {}) => new Promise((res, rej) => { const i = ++id; pending.set(i, { res, rej }); ws.send(JSON.stringify({ id: i, method, params })); });
  await send('Runtime.enable'); await send('Page.enable');
  await send('Emulation.setDeviceMetricsOverride', { width, height, deviceScaleFactor: 1, mobile: false });
  await send('Emulation.setEmulatedMedia', { features: [{ name: 'prefers-color-scheme', value: scheme }] });
  const api = {
    logs,
    send,
    goto: async (url) => { await send('Page.navigate', { url }); await new Promise((r) => setTimeout(r, 600)); },
    eval: async (expr) => {
      const r = await send('Runtime.evaluate', { expression: expr, awaitPromise: true, returnByValue: true });
      if (r.exceptionDetails) throw new Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text);
      return r.result.value;
    },
    waitFor: async (expr, ms = 8000) => {
      const t0 = Date.now();
      while (Date.now() - t0 < ms) { if (await api.eval(`Boolean(${expr})`)) return true; await new Promise((r) => setTimeout(r, 100)); }
      throw new Error('timeout waiting for ' + expr);
    },
    click: async (selectorOrText) => {
      const pos = await api.eval(`(() => { const q = ${JSON.stringify(selectorOrText)}; let el; try { el = document.querySelector(q); } catch { /* plain text */ }
        el = el || [...document.querySelectorAll('button,label,a')].find((b) => b.textContent.trim() === q); if (!el) return null;
        el.scrollIntoView({block:'center'}); const r = el.getBoundingClientRect(); return [r.x + r.width / 2, r.y + r.height / 2]; })()`);
      if (!pos) throw new Error('no element ' + selectorOrText);
      await api.mouse('mousePressed', ...pos); await api.mouse('mouseReleased', ...pos);
    },
    mouse: (type, x, y) => send('Input.dispatchMouseEvent', { type, x, y, button: type === 'mouseMoved' ? 'none' : 'left', buttons: type === 'mouseReleased' ? 0 : 1, clickCount: 1, pointerType: 'mouse' }),
    /** Drag from (x0, y0) to (x1, y1) in page coordinates, in steps. */
    drag: async (x0, y0, x1, y1, steps = 8) => {
      await api.mouse('mouseMoved', x0, y0); await api.mouse('mousePressed', x0, y0);
      for (let i = 1; i <= steps; i++) await api.mouse('mouseMoved', x0 + ((x1 - x0) * i) / steps, y0 + ((y1 - y0) * i) / steps);
      await api.mouse('mouseReleased', x1, y1);
    },
    shot: async (file) => { const { data } = await send('Page.captureScreenshot', { format: 'png' }); (await import('node:fs')).writeFileSync(file, Buffer.from(data, 'base64')); },
    close: async () => { try { await send('Browser.close'); } catch { /* gone */ } proc.kill(); },
  };
  return api;
}
