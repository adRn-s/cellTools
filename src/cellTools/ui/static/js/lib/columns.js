// Decoder of application/x-cellstudio-columns (contract section 4):
// u32 LE header length, UTF-8 JSON header, then the data; column offsets count from the data start.
const TYPED = { float32: Float32Array, uint16: Uint16Array, uint8: Uint8Array };

export function decodeColumns(buf) {
  const view = new DataView(buf);
  const hlen = view.getUint32(0, true);
  const header = JSON.parse(new TextDecoder().decode(new Uint8Array(buf, 4, hlen)));
  const base = 4 + hlen;
  const cols = {};
  const cats = {};
  header.columns.forEach((c, i) => {
    const T = TYPED[c.dtype];
    if (!T) throw new Error(`unknown dtype ${c.dtype} for column ${c.name}`);
    const end = i + 1 < header.columns.length ? header.columns[i + 1].offset : null;
    const bytes = end === null ? buf.byteLength - base - c.offset : end - c.offset;
    // slice() copies: a view would need base + offset to be a multiple of the element size.
    const part = buf.slice(base + c.offset, base + c.offset + Math.min(bytes, header.n * T.BYTES_PER_ELEMENT));
    cols[c.name] = new T(part, 0, header.n);
    if (c.categories) cats[c.name] = c.categories;
  });
  return { n: header.n, cols, categories: cats };
}
