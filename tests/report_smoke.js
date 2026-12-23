// Runs every report tab against real report JSON with the DOM and Plotly
// stubbed, so a JavaScript error in any view fails a test. Usage:
//   node tests/report_smoke.js template.html report.json [report.json ...]
// With SMOKE_SHOW=<element id>, also prints that element's final HTML.
// Each report is also rendered without its headline first, as a report made
// before schema 17 would be, so the final HTML is the report's own.
const fs = require('fs');
const [template, ...reports] = process.argv.slice(2);
const html = fs.readFileSync(template, 'utf8');
const scripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m => m[1]);
// The report reads no score fields (removed in schema 8); drop them from older JSON to prove it.
const withoutScore = r => { delete r.score; delete r.pooled; if (r.meta) delete r.meta.score_version;
  if (r.truth) { delete r.truth.score; delete r.truth.precision; } (r.estimates || []).forEach(e => delete e.pooled); return r; };
const assert = require("assert");
const PREDATES = 'This report predates the summary; rerun vcq to get it.';
const data = reports.flatMap(p => {
  const r = withoutScore(JSON.parse(fs.readFileSync(p, "utf8"))), old = JSON.parse(JSON.stringify(r));
  delete old.headline;
  return [old, r];
});
const js = scripts[scripts.length - 1].replace('/*__DATA__*/null', JSON.stringify(data));

const elements = {};
const element = () => ({innerHTML: '', textContent: '', value: '', classList: {toggle() {}},
  querySelectorAll: () => [], on() {}, removeAllListeners() {}, onclick: null, onchange: null});
global.document = {getElementById: id => (elements[id] = elements[id] || element()), querySelectorAll: () => []};
global.location = {hash: ''};
let draws = 0;
const layouts = {}, drawn = {};  // element id -> the layout and traces last drawn there
global.Plotly = {react: (id, traces, layout) => { draws += 1; layouts[id] = layout; drawn[id] = traces; }, purge() {}};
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
      if (name === 'summary') {
        const note = elements.summary_note.innerHTML;
        assert.strictEqual(note.includes(PREDATES), !report.headline, `summary note: ${note.slice(0, 200)}`);
      }
    }
  }
  // Sample IDs can be all digits: the heatmap's rows are names, one visible row each, never numbers.
  const heat = layouts.chrom_heat, rows = report.chromosomes.samples.length;
  assert.strictEqual(heat.yaxis.type, 'category', 'chromosome heatmap rows must be categories');
  assert(heat.height - heat.margin.t - heat.margin.b >= rows, `${rows} samples in a heatmap ${heat.height} px high`);
  // The window plot zoomed in on each chromosome, then back to the whole genome.
  // Every dropout window is shaded up to 1 in both views, so one with no calls is not mistaken for a gap.
  const dropouts = (report.windows || []).filter(w => ('flag_pass' in w ? w.flag_pass : w.flag) === 'dropout');
  const shaded = () => { const t = drawn.windows.find(t => /^calls missing/.test(t.name)); return t ? t.y : []; };
  let zoomed = 0;
  for (const chrom of new Set((report.windows || []).map(w => w.chrom))) { api.focusWindows(chrom); zoomed += shaded().length; }
  api.focusWindows(null);
  if (drawn.windows) {
    assert.strictEqual(zoomed, dropouts.length, 'dropout windows shaded, one chromosome at a time');
    assert(shaded().length === dropouts.length && shaded().every(y => y === 1), 'dropout windows shaded, whole genome');
  }
}
// Seven tabs, Summary first, and no summary score anywhere in what the views write.
assert.deepStrictEqual(Object.values(api.TAB_LABELS), ["Summary", "Genome summary", "Sample Summary", "Popgen Summary", "Relatedness", "Error Profiles", "Groups"]);
assert.deepStrictEqual(Object.keys(api.TABS), Object.keys(api.TAB_LABELS));
// Chromosomes sort in karyotype order, with or without "chr".
assert.deepStrictEqual(["chrX", "chr10", "chr2", "chr1", "chr22", "chrY"].sort(api.byKaryotype), ["chr1", "chr2", "chr10", "chr22", "chrX", "chrY"]);
assert.deepStrictEqual(["X", "11", "3"].sort(api.byKaryotype), ["3", "11", "X"]);
for (const id of ["cards", "verdicts", "est_table", "redflags", "meta", "summary_precision", "summary_recall", "summary_table"]) {
  const text = elements[id] ? elements[id].innerHTML + elements[id].textContent : "";
  assert(!/\bscore\b|grade|pooled/i.test(text), `${id} mentions the score: ${text.slice(0, 200)}`);
}
console.log(`ok: ${reports.length} report(s), each with and without its headline, ${draws} plots drawn`);
if (process.env.SMOKE_SHOW) console.log(document.getElementById(process.env.SMOKE_SHOW).innerHTML);
