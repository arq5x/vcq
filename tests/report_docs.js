// Checks that the report documents itself: every plot and every table has an
// entry in DOCS saying how it is made and how to read it, and every id that
// is drawn or tabulated while rendering has one. Runs the report with the DOM
// and Plotly stubbed, as report_smoke.js does.
// Usage: node tests/report_docs.js template.html report.json
const assert = require('assert');
const fs = require('fs');
const path = require('path');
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
const api = new Function(js + '\nreturn {TABS, render, DOCS, docHTML, EXPORTS, setTab: t => { tab = t; }};')();

// Every plot and table the page declares, plus the tables made on the fly.
const declared = [...html.matchAll(/<div class="plot" id="(\w+)"/g), ...html.matchAll(/<table id="(\w+)"/g)].map(m => m[1]);
declared.push('rel_trio_table', 'cards');
// So does every answer at the top of the Summary tab, each with a place for its "About" control.
const answers = [...html.matchAll(/class="answer" id="(\w+)_row"/g)].map(m => m[1]).concat('summary_cohort');
assert.strictEqual(answers.length, 6, `summary answers found: ${answers.join(', ')}`);
answers.forEach(id => assert(html.includes(`id="${id}_doc"`), `${id}: nowhere to show its documentation`));
declared.push(...answers);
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
  for (const f of (d.src || '').match(/docs\/[\w./-]+/g) || [])
    assert(fs.existsSync(path.join(__dirname, '..', f)), `${id}: no such file: ${f}`);
}
// Every plot, table and answer works an example with numbers; those off the Summary tab open in plain words.
for (const id of declared) {
  const d = api.DOCS[id], shown = api.docHTML(d);
  assert(/\d/.test(d.example || ''), `${id}: needs a worked example`);
  if (!id.startsWith('summary_')) assert(d.plain && d.plain.length > 40, `${id}: needs an opening in plain words`);
  if (answers.includes(id)) assert(d.calc && d.calc.length > 1, `${id}: needs its calculation, step by step`);
  if (d.methods) d.methods.items.forEach(x => assert(/<i>Example: .*\d/.test(x), `${id}: a method without an example: ${x.slice(0, 60)}`));
  assert(!/undefined|NaN|\[object/.test(shown), `${id}: broken text: ${shown.slice(0, 300)}`);
}
// Every method that ran is explained, and shown with this report's own numbers.
if (report.headline) {
  const named = {summary_precision: report.headline.precision.rows, summary_recall: [report.headline.recall.chosen, ...report.headline.recall.others].filter(Boolean)};
  for (const [id, rows] of Object.entries(named)) {
    const d = api.DOCS[id], text = d.methods.items.join(' ').toLowerCase();
    rows.forEach(x => assert(text.includes(`<b>${x.label.toLowerCase()}.</b>`), `${id}: does not explain ${x.label}`));
    if (rows.length) assert.strictEqual(d.live(report).length, rows.length, `${id}: this report's numbers`);
  }
}
// Each Error Profiles card explains its own calculation, and the Summary tab says what was run.
for (const name of new Set(report.estimates.map(e => e.estimator))) assert(elements.cards.innerHTML.includes(`docs/estimators/${name}.md`), `${name}: its card does not say how it is calculated`);
const ran = elements.run_record.innerHTML;
assert(!/undefined|NaN|\[object/.test(ran + elements.cards.innerHTML), 'broken text in the run record or cards');
if (report.provenance) report.provenance.inputs.forEach(f => assert(ran.includes(f.path) || ran.includes(f.absolute), `run record: ${f.path} missing`));
console.log(`ok: ${Object.keys(api.DOCS).length} plots, tables and answers documented`);
