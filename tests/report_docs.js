// Checks that the report documents itself: every plot and every table has an
// entry in DOCS saying how it is made and how to read it, and every id that
// is drawn or tabulated while rendering has one. Runs the report with the DOM
// and Plotly stubbed, as report_smoke.js does.
// Usage: node tests/report_docs.js template.html report.json
const assert = require('assert');
const fs = require('fs');
const [template, reportPath] = process.argv.slice(2);
const html = fs.readFileSync(template, 'utf8');
const scripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m => m[1]);
// The report reads no score fields (removed in schema 8); drop them from older JSON to prove it.
const withoutScore = r => { delete r.score; delete r.pooled; if (r.meta) delete r.meta.score_version;
  if (r.truth) { delete r.truth.score; delete r.truth.precision; } (r.estimates || []).forEach(e => delete e.pooled); return r; };
const report = withoutScore(JSON.parse(fs.readFileSync(reportPath, "utf8")));
const js = scripts[scripts.length - 1].replace('/*__DATA__*/null', JSON.stringify([report]));

const elements = {};
const element = () => ({innerHTML: '', textContent: '', value: '', classList: {toggle() {}, contains: () => false},
  querySelectorAll: () => [], on() {}, removeAllListeners() {}, onclick: null, onchange: null});
global.document = {getElementById: id => (elements[id] = elements[id] || element()), querySelectorAll: () => []};
global.location = {hash: ''};
const used = new Set();
global.Plotly = {react: id => used.add(id), purge() {}};
const api = new Function(js + '\nreturn {TABS, render, DOCS, EXPORTS, setTab: t => { tab = t; }};')();

// Every plot and table the page declares, plus the tables made on the fly.
const declared = [...html.matchAll(/<div class="plot" id="(\w+)"/g), ...html.matchAll(/<table id="(\w+)"/g)].map(m => m[1]);
declared.push('rel_trio_table', 'cards');
assert(declared.length > 25, `only ${declared.length} plots and tables found`);

for (const name of Object.keys(api.TABS)) {
  api.setTab(name);
  api.render();
}
Object.keys(api.EXPORTS).forEach(id => used.add(id));

const missing = [...new Set([...declared, ...used])].filter(id => !api.DOCS[id]);
assert.deepStrictEqual(missing, [], `undocumented: ${missing.join(', ')}`);
for (const [id, d] of Object.entries(api.DOCS)) {
  assert(d.title && d.how && d.read, `${id}: needs title, how and read`);
  assert(d.how.length > 80 && d.read.length > 80, `${id}: too short to explain anything`);
  assert(!/TODO|FIXME/.test(JSON.stringify(d)), `${id}: placeholder text`);
}
console.log(`ok: ${Object.keys(api.DOCS).length} plots and tables documented`);
