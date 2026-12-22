// A small markdown renderer for the documentation panel: headings, paragraphs, lists, tables, fenced
// code, block quotes, rules, emphasis, inline code, links and images. No dependency. Every piece of text
// is escaped; links go only to http(s) or to a document the server serves (see ALLOWED), never elsewhere.

/** The files server/docs.py serves, by URL path below /docs/ (keep in step with its ALLOWED pattern). */
export const ALLOWED = /^(?:README\.md|doublet_tools\.md|(?:cellstudio|benchmarks)\/[A-Za-z0-9_.-]+\.md|cellstudio\/img\/[A-Za-z0-9_.-]+\.png)$/;

export const esc = (s) => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
export const slug = (t) => t.toLowerCase().replace(/[`*]/g, '').replace(/[^\w\s-]/g, '').trim().replace(/\s/g, '-');

/** A `doc` string of the schema ("docs/benchmarks/x.md", "README cellQC-rna") -> {rel, focus?} or null. */
export function docTarget(doc) {
  const readme = /^README (\S+)$/.exec(doc);
  if (readme) return { rel: 'README.md', focus: readme[1] };
  const m = /^docs\/(.+)$/.exec(doc);
  return m && ALLOWED.test(m[1]) ? { rel: m[1] } : null;
}

/** A link or image target written in document `base` -> {rel, hash} of a served file, or null. */
export function resolveDoc(base, href) {
  const i = href.indexOf('#');
  const path = i < 0 ? href : href.slice(0, i), hash = i < 0 ? '' : href.slice(i + 1);
  if (!path) return { rel: base, hash };
  const out = base === 'README.md' ? [] : ['docs', ...base.split('/').slice(0, -1)];
  for (const seg of path.split('/')) {
    if (seg === '..') out.pop();
    else if (seg && seg !== '.') out.push(seg);
  }
  const full = out.join('/');
  const rel = full === 'README.md' ? full : full.startsWith('docs/') ? full.slice(5) : null;
  return rel && ALLOWED.test(rel) ? { rel, hash } : null;
}

const emphasis = (s) => s
  .replace(/\*\*([^*]+)\*\*/g, '<strong>$1</strong>')
  .replace(/(^|[^\w*])\*([^*\s][^*]*)\*(?!\w)/g, '$1<em>$2</em>')
  .replace(/(^|[^\w])_([^_\s][^_]*)_(?!\w)/g, '$1<em>$2</em>');

function inline(src, base) {
  const stash = [];
  const keep = (h) => `\u0000${stash.push(h) - 1}\u0000`;
  let s = src.replace(/`([^`]+)`/g, (_, c) => keep(`<code>${esc(c)}</code>`));
  s = esc(s);
  s = s.replace(/!\[([^\]]*)\]\(([^)\s]+)\)/g, (_, alt, href) => {
    const t = resolveDoc(base, href);
    return keep(t && t.rel.endsWith('.png') ? `<img src="/docs/${t.rel}" alt="${alt}" loading="lazy">` : alt);
  });
  s = s.replace(/\[([^\]]+)\]\(([^)\s]+)\)/g, (_, label, href) => {
    if (/^https?:\/\//.test(href)) return keep(`<a href="${href}" target="_blank" rel="noopener noreferrer">${emphasis(label)}</a>`);
    const t = resolveDoc(base, href.replace(/&amp;/g, '&'));
    if (!t || t.rel.endsWith('.png')) return keep(`<span class="nolink" title="not served by the panel">${emphasis(label)}</span>`);
    return keep(`<a href="/docs/${t.rel}" data-doc="${t.rel}" data-hash="${esc(t.hash)}">${emphasis(label)}</a>`);
  });
  s = emphasis(s);
  while (s.includes('\u0000')) s = s.replace(/\u0000(\d+)\u0000/g, (_, n) => stash[+n]);
  return s;
}

const ITEM = /^(\s*)([-*+]|\d+[.)])\s+(.*)$/;
const indentOf = (l) => /^\s*/.exec(l)[0].length;
const TABLE_RULE = /^\s*\|?\s*:?-+:?\s*(\|\s*:?-+:?\s*)*\|?\s*$/;
const cells = (l) => l.trim().replace(/^\|/, '').replace(/\|$/, '').replace(/\\\|/g, '\u0001').split('|').map((c) => c.replace(/\u0001/g, '|').trim());
const startsBlock = (l, next) => /^(#{1,6}\s|```|>|\s*([-*_])\2{2,}\s*$)/.test(l) || ITEM.test(l) || (l.includes('|') && next !== undefined && TABLE_RULE.test(next) && next.includes('-'));

function blocks(lines, base, ids) {
  const out = [];
  let i = 0;
  while (i < lines.length) {
    const l = lines[i];
    if (!l.trim()) { i++; continue; }
    const fence = /^```\s*(\S*)/.exec(l);
    if (fence) {
      const body = [];
      for (i++; i < lines.length && !/^```/.test(lines[i]); i++) body.push(lines[i]);
      i++;
      out.push(`<pre><code>${esc(body.join('\n'))}</code></pre>`);
      continue;
    }
    const h = /^(#{1,6})\s+(.*?)\s*#*\s*$/.exec(l);
    if (h) {
      const n = h[1].length, base0 = slug(h[2]);
      const seen = ids[base0] = (ids[base0] ?? -1) + 1;
      out.push(`<h${n} id="${base0}${seen ? '-' + seen : ''}">${inline(h[2], base)}</h${n}>`);
      i++;
      continue;
    }
    if (/^\s*([-*_])\1{2,}\s*$/.test(l)) { out.push('<hr>'); i++; continue; }
    if (l.includes('|') && i + 1 < lines.length && TABLE_RULE.test(lines[i + 1]) && lines[i + 1].includes('-')) {
      const head = cells(l);
      const rows = [];
      for (i += 2; i < lines.length && lines[i].includes('|') && lines[i].trim(); i++) rows.push(cells(lines[i]));
      out.push(`<div class="md-table"><table><thead><tr>${head.map((c) => `<th>${inline(c, base)}</th>`).join('')}</tr></thead><tbody>`
        + rows.map((r) => `<tr>${r.map((c) => `<td>${inline(c, base)}</td>`).join('')}</tr>`).join('') + '</tbody></table></div>');
      continue;
    }
    if (/^>/.test(l)) {
      const q = [];
      for (; i < lines.length && /^>/.test(lines[i]); i++) q.push(lines[i].replace(/^>\s?/, ''));
      out.push(`<blockquote>${blocks(q, base, ids)}</blockquote>`);
      continue;
    }
    const m0 = ITEM.exec(l);
    if (m0) {
      const lead = m0[1].length, tag = /\d/.test(m0[2]) ? 'ol' : 'ul', items = [];
      while (i < lines.length) {
        const m = ITEM.exec(lines[i]);
        if (!m || m[1].length !== lead) break;
        const body = [m[3]];
        i++;
        while (i < lines.length) {
          const t = lines[i];
          if (!t.trim()) {
            let j = i;
            while (j < lines.length && !lines[j].trim()) j++;
            if (j < lines.length && indentOf(lines[j]) > lead) { body.push(''); i = j; continue; }
            break;
          }
          if (indentOf(t) > lead) { body.push(t.slice(Math.min(indentOf(t), lead + 2))); i++; continue; }
          if (!ITEM.test(t) && !startsBlock(t, lines[i + 1])) { body.push(t); i++; continue; }
          break;
        }
        const tight = !body.includes('');
        let h = blocks(body, base, ids);
        if (tight) h = h.replace(/^<p>([\s\S]*?)<\/p>/, '$1');
        items.push(`<li>${h}</li>`);
      }
      out.push(`<${tag}>${items.join('')}</${tag}>`);
      continue;
    }
    const para = [l];
    for (i++; i < lines.length && lines[i].trim() && !startsBlock(lines[i], lines[i + 1]); i++) para.push(lines[i]);
    out.push(`<p>${inline(para.join('\n'), base)}</p>`);
  }
  return out.join('\n');
}

/** HTML of markdown `src` that is the document `base` (its URL path below /docs/; relative links resolve from it). */
export function renderMarkdown(src, base) {
  return blocks(src.replace(/\r\n?/g, '\n').split('\n'), base, {});
}
