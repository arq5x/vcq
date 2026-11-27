// Runs every report tab against real report JSON with the DOM and Plotly
// stubbed, so a JavaScript error in any view fails a test. Usage:
//   node tests/report_smoke.js template.html report.json [report.json ...]
// With SMOKE_SHOW=<element id>, also prints that element's final HTML.
const fs = require('fs');
const [template, ...reports] = process.argv.slice(2);
const html = fs.readFileSync(template, 'utf8');
const scripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(m => m[1]);
const data = reports.map(p => JSON.parse(fs.readFileSync(p, 'utf8')));
const js = scripts[scripts.length - 1].replace('/*__DATA__*/null', JSON.stringify(data));

const elements = {};
const element = () => ({innerHTML: '', textContent: '', value: '', classList: {toggle() {}},
  querySelectorAll: () => [], on() {}, removeAllListeners() {}, onclick: null, onchange: null});
global.document = {getElementById: id => (elements[id] = elements[id] || element()), querySelectorAll: () => []};
global.location = {hash: ''};
let draws = 0;
global.Plotly = {react: () => { draws += 1; }, purge() {}};
const run = new Function(js + '\nreturn {TABS, render, setTab: t => { tab = t; }, setCur: i => { cur = i; }, setSelected: s => { selected = s; }};');
const api = run();
for (const [i, report] of data.entries()) {
  api.setCur(i);
  const someone = report.samples[0] && report.samples[0].sample;
  for (const sel of [null, someone]) {
    api.setSelected(sel);
    for (const name of Object.keys(api.TABS)) {
      if (name === 'compare' && data.length < 2) continue;
      api.setTab(name);
      api.render();
    }
  }
}
console.log(`ok: ${data.length} report(s), ${draws} plots drawn`);
if (process.env.SMOKE_SHOW) console.log(document.getElementById(process.env.SMOKE_SHOW).innerHTML);
