// Checks the report's exports: every plot drawn gets CSV and SVG export
// buttons, every table gets a CSV export, and the CSV writers are correct.
// Runs the report with the DOM and Plotly stubbed, as report_smoke.js does.
// Usage: node tests/report_export.js template.html report.json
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
const element = () => ({innerHTML: '', textContent: '', value: '', classList: {toggle() {}},
  querySelectorAll: () => [], on() {}, removeAllListeners() {}, onclick: null, onchange: null});
global.document = {getElementById: id => (elements[id] = elements[id] || element()), querySelectorAll: () => []};
global.location = {hash: ''};
const configs = {};
global.Plotly = {react: (id, traces, layout, config) => { configs[id] = config; }, purge() {}};
const api = new Function(js + '\nreturn {TABS, render, EXPORTS, tracesCSV, rowsCSV, setTab: t => { tab = t; }};')();

// rowsCSV: union of keys in first-seen order, RFC 4180 quoting, nulls empty.
assert.strictEqual(
  api.rowsCSV([{a: 1, b: 'x,y'}, {a: null, c: 'say "hi"\nthere'}]),
  'a,b,c\r\n1,"x,y",\r\n,,"say ""hi""\nthere"\r\n');
assert.strictEqual(api.rowsCSV([{a: 1, b: 2}], ['b']), 'b,a\r\n2,1\r\n');  // shown columns first
assert.strictEqual(api.rowsCSV([]), '');

// tracesCSV: long format, one row per point; error bars as low/high; heatmaps one row per cell.
const scatter = {type: 'scatter', name: 'est', x: [0.5, 2], y: ['a', 'b'], text: ['t1', 't2'],
  error_x: {type: 'data', array: [0.1, 0.2], arrayminus: [0.05, 0.1]}};
assert.strictEqual(api.tracesCSV([scatter]),
  'trace,type,x,y,x_low,x_high,text\r\nest,scatter,0.5,a,0.45,0.6,t1\r\nest,scatter,2,b,1.9,2.2,t2\r\n');
const heat = {type: 'heatmap', x: ['chr1', 'chr2'], y: ['S1'], z: [[1.5, null]]};
assert.strictEqual(api.tracesCSV([heat]), 'trace,type,x,y,z\r\ntrace 1,heatmap,chr1,S1,1.5\r\ntrace 1,heatmap,chr2,S1,\r\n');
assert.strictEqual(api.tracesCSV([{type: 'bar', name: 'n', x: [1, 2], y: [3]}]),
  'trace,type,x,y\r\nn,bar,1,3\r\nn,bar,2,\r\n');

// Every plot drawn while rendering every tab carries the export buttons.
for (const name of Object.keys(api.TABS)) {
  api.setTab(name);
  api.render();
}
const plots = Object.keys(configs);
assert(plots.length > 5, `only ${plots.length} plots drawn`);
for (const id of plots) {
  const names = (configs[id].modeBarButtonsToAdd || []).map(b => b.name);
  assert(names.includes('Download data as CSV') && names.includes('Download plot as SVG'), `${id}: ${names}`);
  assert.strictEqual(configs[id].displayModeBar, true, id);
  // No button may send the data off the machine (Plotly's Chart Studio).
  assert(configs[id].modeBarButtonsToRemove.includes('sendDataToCloud') && configs[id].showSendToCloud === false
    && configs[id].showEditInChartStudio === false, id);
  assert(configs[id].toImageButtonOptions.filename.includes(id), id);
}
// Every table with rows is registered for CSV export, with all its rows.
const tables = Object.keys(api.EXPORTS);
assert(tables.includes('est_table') && tables.includes('sample_table'), tables.join(','));
assert.strictEqual(api.EXPORTS.sample_table.rows.length, report.samples.length);
console.log(`ok: ${plots.length} plots and ${tables.length} tables exportable`);
