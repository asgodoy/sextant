// Extracts the computational modules of the released Sextant Events page into lib/core.js (no DOM).
const fs = require('fs');
const html = fs.readFileSync(process.argv[2] || 'pages/events.html', 'utf8');
const byId = (id) => { const m = html.match(new RegExp('<script id="' + id + '">([\\s\\S]*?)</script>')); if (!m) throw new Error('block ' + id + ' not found'); return m[1]; };
// anonymous blocks: the campaign analysis (after ligcore) and the figure export (SXFIG)
const anon = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map((m) => m[1]);
const analysis = anon.find((s) => s.includes('async function analyse(ds, optsIn, runner, ui)'));
const sxfig = anon.find((s) => s.includes('const SXFIG = {}'));
if (!analysis || !sxfig) throw new Error('analysis or figure block not found');
const parts = ['sfcif2mtz', 'mrcore', 'rffft', 'evcore', 'ligcore'].map(byId).concat([analysis, sxfig]);
const out = '/* Generated from Sextant Events (pages/events.html) by build-core.js. Do not edit. */\n' +
  'const self = globalThis; const window = undefined;\n' + parts.join('\n;\n') +
  '\n;module.exports = { EV: globalThis.EV, MR: globalThis.MR, SXFIG: globalThis.SXFIG, SFCIF: globalThis.SFCIF };\n';
fs.writeFileSync('lib/core.js', out);
console.log('lib/core.js', (out.length / 1e6).toFixed(2), 'MB');
