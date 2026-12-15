// Unit tests of the docs panel's markdown renderer: node --test src/cellTools/ui/mock/tests/markdown.mjs
import test from 'node:test';
import assert from 'node:assert/strict';
import { renderMarkdown, docTarget, resolveDoc, slug } from '../../static/js/lib/markdown.js';

test('docTarget maps the schema doc strings, and only served files', () => {
  assert.deepEqual(docTarget('docs/benchmarks/neighbors_k_auto.md'), { rel: 'benchmarks/neighbors_k_auto.md' });
  assert.deepEqual(docTarget('docs/doublet_tools.md'), { rel: 'doublet_tools.md' });
  assert.deepEqual(docTarget('README cellQC-rna'), { rel: 'README.md', focus: 'cellQC-rna' });
  for (const bad of ['docs/tutorials/a.md', 'docs/../pyproject.toml', 'docs/benchmarks/x.tsv', 'src/a.py', 'docs/cellstudio/../../x.md', '']) {
    assert.equal(docTarget(bad), null, bad);
  }
});

test('resolveDoc resolves relative to the document and never leaves the whitelist', () => {
  assert.deepEqual(resolveDoc('cellstudio/guide.md', 'container.md'), { rel: 'cellstudio/container.md', hash: '' });
  assert.deepEqual(resolveDoc('cellstudio/guide.md', '../benchmarks/a.md#top'), { rel: 'benchmarks/a.md', hash: 'top' });
  assert.deepEqual(resolveDoc('cellstudio/guide.md', 'img/02-qc.png'), { rel: 'cellstudio/img/02-qc.png', hash: '' });
  assert.deepEqual(resolveDoc('cellstudio/guide.md', '#cluster'), { rel: 'cellstudio/guide.md', hash: 'cluster' });
  assert.deepEqual(resolveDoc('README.md', 'docs/benchmarks/a.md'), { rel: 'benchmarks/a.md', hash: '' });
  assert.deepEqual(resolveDoc('cellstudio/guide.md', '../../README.md'), { rel: 'README.md', hash: '' });
  for (const [base, href] of [['README.md', '../x.md'], ['cellstudio/guide.md', '../../../etc/passwd'], ['README.md', 'docs/tutorials/a.md'],
    ['cellstudio/guide.md', '../../pyproject.toml'], ['README.md', '%2e%2e/x.md'], ['README.md', 'javascript:alert(1)'], ['README.md', '/etc/passwd']]) {
    assert.equal(resolveDoc(base, href), null, href);
  }
});

test('headings, paragraphs, emphasis, code', () => {
  const h = renderMarkdown('# Title: a `b`\n\ntext with **bold**, *it* and `x_y_z` and snake_case_word\n\n```\n<b>&\n```\n', 'README.md');
  assert.match(h, /<h1 id="title-a-b">Title: a <code>b<\/code><\/h1>/);
  assert.match(h, /<strong>bold<\/strong>, <em>it<\/em> and <code>x_y_z<\/code> and snake_case_word/);
  assert.match(h, /<pre><code>&lt;b&gt;&amp;<\/code><\/pre>/);
});

test('everything is escaped; no raw html or script urls get through', () => {
  const h = renderMarkdown('<script>alert(1)</script> [x](javascript:alert(1)) ![i](http://e/x.png) [y](http://e.org/?a=1&b="2")\n', 'README.md');
  assert.ok(!h.includes('<script'));
  assert.ok(!/href="javascript/.test(h));
  assert.ok(!/<img/.test(h));   // only served pngs become images
  assert.match(h, /<span class="nolink"[^>]*>x<\/span>/);
  assert.match(h, /<a href="http:\/\/e\.org\/\?a=1&amp;b=&quot;2&quot;" target="_blank" rel="noopener noreferrer">y<\/a>/);
});

test('links to served documents carry data-doc, others are plain', () => {
  const h = renderMarkdown('[a](../benchmarks/neighbors_k_auto.md#x) [b](../../pyproject.toml) ![p](img/02-qc.png)', 'cellstudio/guide.md');
  assert.match(h, /<a href="\/docs\/benchmarks\/neighbors_k_auto\.md" data-doc="benchmarks\/neighbors_k_auto\.md" data-hash="x">a<\/a>/);
  assert.match(h, /<span class="nolink"[^>]*>b<\/span>/);
  assert.match(h, /<img src="\/docs\/cellstudio\/img\/02-qc\.png" alt="p"/);
});

test('tables and nested lists', () => {
  const h = renderMarkdown('| a | b |\n|---|:-:|\n| `x\\|y` | 2 |\n\n- one\n  - nested\n- two\n\n1. first\n2. second\n', 'README.md');
  assert.match(h, /<th>a<\/th><th>b<\/th>/);
  assert.match(h, /<td><code>x\|y<\/code><\/td><td>2<\/td>/);
  assert.match(h, /<ul><li>one\s*<ul><li>nested<\/li><\/ul><\/li><li>two<\/li><\/ul>/);
  assert.match(h, /<ol><li>first<\/li><li>second<\/li><\/ol>/);
});

test('slug follows the GitHub form and repeated headings stay unique', () => {
  assert.equal(slug('Load a file (YAML)'), 'load-a-file-yaml');
  const h = renderMarkdown('## Same\n\n## Same\n', 'README.md');
  assert.match(h, /id="same"[\s\S]*id="same-1"/);
});
