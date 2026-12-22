// Colour-blind-safe colours, used the same way on every screen.
// kept = blue, removed = vermillion, before/ghost = grey (Okabe-Ito).
export const KEPT = '#0072B2';
export const REMOVED = '#D55E00';
export const CAT = ['#0072B2', '#E69F00', '#009E73', '#CC79A7', '#56B4E9', '#D55E00', '#F0E442', '#7F7F7F',
  '#44AA99', '#882255', '#117733', '#AA4499'];
// QC view (all cells on a UMAP): passes in a quiet grey so the removed cells stand out; one colour per gate.
export const REMOVED_BY_COLOURS = {
  pass: '#C4C9CF', min_genes: '#E69F00', max_genes: '#9A6A00', min_counts: '#CC79A7', max_counts: '#882255',
  min_complexity: '#009E73', min_pct_mt: '#56B4E9', max_pct_mt: '#D55E00', several: '#222222',
};
// viridis, 9 stops: sequential scale for continuous metrics (pct_mt).
const VIRIDIS = ['#440154', '#472d7b', '#3b528b', '#2c728e', '#21918c', '#28ae80', '#5ec962', '#addc30', '#fde725'];

const hex = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16));
const STOPS = VIRIDIS.map(hex);

/** 256-entry LUT of packed ABGR uint32 (little-endian RGBA pixels) along viridis. */
export function sequentialLut() {
  const lut = new Uint32Array(256);
  for (let i = 0; i < 256; i++) {
    const x = (i / 255) * (STOPS.length - 1);
    const j = Math.min(STOPS.length - 2, Math.floor(x));
    const f = x - j;
    const c = STOPS[j].map((v, k) => Math.round(v + (STOPS[j + 1][k] - v) * f));
    lut[i] = (255 << 24) | (c[2] << 16) | (c[1] << 8) | c[0];
  }
  return lut;
}
export const packRgb = (h, alpha = 255) => { const [r, g, b] = hex(h); return (alpha << 24) | (b << 16) | (g << 8) | r; };
export const viridisCss = () => `linear-gradient(90deg, ${VIRIDIS.join(', ')})`;
