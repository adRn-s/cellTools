// Canvas helpers shared by every plot: sizing, theme colours, axes, draggable lines.
import { useRef, useEffect, useCallback } from '../vendor.js';
import { fmt } from './qcmath.js';

export function theme() {
  const cs = getComputedStyle(document.documentElement);
  const g = (n) => cs.getPropertyValue(n).trim();
  return { fg: g('--fg'), muted: g('--muted'), grid: g('--grid'), bg: g('--panel'), accent: g('--accent'),
    kept: g('--kept'), removed: g('--removed'), ghost: g('--ghost'), warn: g('--warn'), suggest: g('--suggest') };
}

/** Linear map from [d0, d1] to [r0, r1]. */
export const lin = (d0, d1, r0, r1) => { const k = (r1 - r0) / (d1 - d0 || 1); const f = (v) => r0 + (v - d0) * k; f.inv = (p) => d0 + (p - r0) / k; return f; };

/**
 * A canvas that redraws (rAF-coalesced) when `deps` change, when it is resized, and when the
 * colour scheme flips. `draw(ctx, w, h, theme)` works in CSS pixels.
 */
export function useCanvas(draw, deps) {
  const ref = useRef(null);
  const drawRef = useRef(draw);
  drawRef.current = draw;
  const raf = useRef(0);
  const paint = useCallback(() => {
    raf.current = 0;
    const c = ref.current;
    if (!c) return;
    const dpr = window.devicePixelRatio || 1;
    const w = c.clientWidth, h = c.clientHeight;
    if (!w || !h) return;
    if (c.width !== Math.round(w * dpr) || c.height !== Math.round(h * dpr)) { c.width = Math.round(w * dpr); c.height = Math.round(h * dpr); }
    const ctx = c.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    drawRef.current(ctx, w, h, theme());
  }, []);
  const schedule = useCallback(() => { if (!raf.current) raf.current = requestAnimationFrame(paint); }, []);
  useEffect(() => {
    const ro = new ResizeObserver(schedule);
    ro.observe(ref.current);
    const mq = window.matchMedia('(prefers-color-scheme: dark)');
    mq.addEventListener('change', schedule);
    return () => { ro.disconnect(); mq.removeEventListener('change', schedule); cancelAnimationFrame(raf.current); };
  }, []);
  useEffect(schedule, deps);
  return ref;
}

/**
 * Pointer dragging of lines drawn on a canvas. `api.current` = {
 *   hit(x, y) -> {id, cursor} | null,   // 6 px tolerance is the caller's business
 *   move(id, x, y), end(id) }
 */
export function useLineDrag(ref, api) {
  useEffect(() => {
    const c = ref.current;
    let active = null;
    const pos = (e) => { const r = c.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
    const down = (e) => {
      const [x, y] = pos(e);
      const h = api.current.hit(x, y);
      if (!h) return;
      active = h.id;
      c.setPointerCapture(e.pointerId);
      e.preventDefault();
    };
    const move = (e) => {
      const [x, y] = pos(e);
      if (active !== null) { api.current.move(active, x, y); return; }
      const h = api.current.hit(x, y);
      c.style.cursor = h ? h.cursor : 'default';
    };
    const up = () => { if (active !== null) { const id = active; active = null; api.current.end(id); } };
    c.addEventListener('pointerdown', down);
    c.addEventListener('pointermove', move);
    c.addEventListener('pointerup', up);
    c.addEventListener('pointercancel', up);
    return () => { c.removeEventListener('pointerdown', down); c.removeEventListener('pointermove', move); c.removeEventListener('pointerup', up); c.removeEventListener('pointercancel', up); };
  }, []);
}

/** Axes with ticks and grid. `xs`/`ys`: {f: scale fn, ticks: [{v (transformed), label}]}. */
export function drawAxes(ctx, box, xs, ys, th, { xlabel, ylabel } = {}) {
  ctx.font = '11px system-ui, sans-serif';
  ctx.strokeStyle = th.grid; ctx.fillStyle = th.muted; ctx.lineWidth = 1;
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (const t of xs.ticks) {
    const x = Math.round(xs.f(t.v)) + 0.5;
    ctx.beginPath(); ctx.moveTo(x, box.t); ctx.lineTo(x, box.b); ctx.stroke();
    ctx.fillText(t.label, x, box.b + 4);
  }
  ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (const t of ys.ticks) {
    const y = Math.round(ys.f(t.v)) + 0.5;
    ctx.beginPath(); ctx.moveTo(box.l, y); ctx.lineTo(box.r, y); ctx.stroke();
    ctx.fillText(t.label, box.l - 5, y);
  }
  ctx.fillStyle = th.fg; ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
  if (xlabel) ctx.fillText(xlabel, (box.l + box.r) / 2, box.b + 32 > ctx.canvas.clientHeight ? ctx.canvas.clientHeight : box.b + 32);
  if (ylabel) { ctx.save(); ctx.translate(11, (box.t + box.b) / 2); ctx.rotate(-Math.PI / 2); ctx.textBaseline = 'top'; ctx.fillText(ylabel, 0, -2); ctx.restore(); }
}

/** A labelled threshold line; `vertical` runs top to bottom. */
export function drawLine(ctx, box, vertical, p, color, label, { dash = [], align = 'left', active = false, row = 0, grip = true } = {}) {
  ctx.save();
  ctx.strokeStyle = color; ctx.fillStyle = color; ctx.lineWidth = active ? 2.5 : 1.75; ctx.setLineDash(dash);
  ctx.beginPath();
  if (vertical) { ctx.moveTo(p, box.t); ctx.lineTo(p, box.b); } else { ctx.moveTo(box.l, p); ctx.lineTo(box.r, p); }
  ctx.stroke();
  ctx.setLineDash([]);
  ctx.font = '600 11px system-ui, sans-serif';
  if (vertical) {
    const w = ctx.measureText(label).width;
    const x = align === 'left' ? p + 4 : p - 4 - w;
    ctx.textAlign = 'left'; ctx.textBaseline = 'top';
    ctx.fillText(label, Math.max(box.l, Math.min(box.r - w, x)), box.t + 2 + 14 * row);
    // a grip so that the line looks draggable
    if (grip) ctx.fillRect(p - 3, (box.t + box.b) / 2 - 10, 6, 20);
  } else {
    ctx.textAlign = 'right'; ctx.textBaseline = 'bottom';
    ctx.fillText(label, box.r - 2, p - 2);
    ctx.fillRect((box.l + box.r) / 2 - 10, p - 3, 20, 6);
  }
  ctx.restore();
}

export const labelTicks = (vals, f = fmt) => vals.map((v) => ({ v, label: f(v) }));
