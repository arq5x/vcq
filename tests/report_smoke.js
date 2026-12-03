// Runs every report tab against real report JSON with the DOM and Plotly
// stubbed, so a JavaScript error in any view fails a test. Usage:
//   node tests/report_smoke.js template.html report.json [report.json ...]
// With SMOKE_SHOW=<element id>, also prints that element's final HTML.
const fs = require('fs');
const [template, ...reports] = process.argv.slice(2);
const html = fs.readFileSync(template, 'utf8');
const scripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m => m[1]);
// The report reads no score fields (removed in schema 8); drop them from older JSON to prove it.
const withoutScore = r => { delete r.score; delete r.pooled; if (r.meta) delete r.meta.score_version;
  if (r.truth) { delete r.truth.score; delete r.truth.precision; } (r.estimates || []).forEach(e => delete e.pooled); return r; };
const data = reports.map(p => withoutScore(JSON.parse(fs.readFileSync(p, "utf8"))));
const js = scripts[scripts.length - 1].replace('/*__DATA__*/null', JSON.stringify(data));

const elements = {};
const element = () => ({innerHTML: '', textContent: '', value: '', classList: {toggle() {}},
  querySelectorAll: () => [], on() {}, removeAllListeners() {}, onclick: null, onchange: null});
global.document = {getElementById: id => (elements[id] = elements[id] || element()), querySelectorAll: () => []};
global.location = {hash: ''};
let draws = 0;
global.Plotly = {react: () => { draws += 1; }, purge() {}};
const run = new Function(js + "\nreturn {TABS, TAB_LABELS, render, focusWindows, byKaryotype, setTab: t => { tab = t; }, setCur: i => { cur = i; }, setSelected: s => { selected = s; }};");
const api = run();
for (const [i, report] of data.entries()) {
  api.setCur(i);
  const someone = report.samples[0] && report.samples[0].sample;
  for (const sel of [null, someone]) {
    api.setSelected(sel);
    for (const name of Object.keys(api.TABS)) {
      api.setTab(name);
      api.render();
    }
  }
  // The window plot zoomed in on each chromosome, then back to the whole genome.
  for (const chrom of new Set((report.windows || []).map(w => w.chrom))) api.focusWindows(chrom);
  api.focusWindows(null);
}
// Five tabs, in this order, and no summary score anywhere in what the views write.
const assert = require("assert");
assert.deepStrictEqual(Object.values(api.TAB_LABELS), ["Genome summary", "Sample Summary", "Popgen Summary", "Relatedness", "Error Profiles"]);
assert.deepStrictEqual(Object.keys(api.TABS), Object.keys(api.TAB_LABELS));
// Chromosomes sort in karyotype order, with or without "chr".
assert.deepStrictEqual(["chrX", "chr10", "chr2", "chr1", "chr22", "chrY"].sort(api.byKaryotype), ["chr1", "chr2", "chr10", "chr22", "chrX", "chrY"]);
assert.deepStrictEqual(["X", "11", "3"].sort(api.byKaryotype), ["3", "11", "X"]);
for (const id of ["cards", "verdicts", "est_table", "redflags", "meta"]) {
  const text = elements[id] ? elements[id].innerHTML + elements[id].textContent : "";
  assert(!/\bscore\b|grade|pooled/i.test(text), `${id} mentions the score: ${text.slice(0, 200)}`);
}
console.log(`ok: ${data.length} report(s), ${draws} plots drawn`);
if (process.env.SMOKE_SHOW) console.log(document.getElementById(process.env.SMOKE_SHOW).innerHTML);
