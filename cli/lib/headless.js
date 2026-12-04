'use strict';
/* Runs a released Sextant page (mr.html, refine.html) without a browser: the page's own code, in a DOM made by jsdom.
 * No Chromium, no WebGPU. The page falls back to running its engine on this thread ("inline worker"); when a kernel
 * server is given, the engine's GPU backends are replaced by the CUDA ones. */
const { JSDOM, VirtualConsole } = require('jsdom');
const fs = require('fs');
const path = require('path');
const { mrBackend, rfMakeGPU, useRealm } = require('./kernels');

function stubs(w, gpuName) {
  class RO { observe() {} unobserve() {} disconnect() {} }
  w.ResizeObserver = RO; w.IntersectionObserver = RO;
  w.matchMedia = w.matchMedia || (() => ({ matches: false, addEventListener() {}, removeEventListener() {}, addListener() {}, removeListener() {} }));
  const noop2d = () => new Proxy(function () {}, {
    get(t, k) {
      if (k === 'measureText') return () => ({ width: 0 });
      if (k === 'getImageData' || k === 'createImageData') return (a, b, c, d) => ({ data: new Uint8ClampedArray(4 * Math.max(1, (c || a) * (d || b))), width: c || a, height: d || b });
      if (typeof k === 'symbol') return undefined;
      return () => noop2d();
    },
    set() { return true; }, apply() { return noop2d(); },
  });
  w.HTMLCanvasElement.prototype.getContext = function (kind) { return kind === '2d' ? noop2d() : null; }; // no WebGL: the 3D view stays off
  w.HTMLCanvasElement.prototype.toDataURL = () => 'data:,'; w.HTMLCanvasElement.prototype.toBlob = (cb) => cb(null);
  w.scrollTo = () => {}; w.Element.prototype.scrollIntoView = function () {};
  for (const k of ['TextEncoder', 'TextDecoder', 'CompressionStream', 'DecompressionStream', 'Blob', 'File', 'Response', 'ReadableStream', 'performance', 'structuredClone', 'crypto']) {
    try { if (globalThis[k] && (!(k in w) || k === 'Blob' || k === 'File' || k === 'Response')) w[k] = globalThis[k]; } catch (e) { /* keep jsdom's */ }
  }
  w.URL.createObjectURL = () => { throw new Error('no blob URLs in the command-line build'); }; w.URL.revokeObjectURL = () => {};
  w.Worker = undefined; // engines run inline on this thread
  if (gpuName) { // lets the page offer its GPU mode; the adapter is never used, the backends are replaced below
    Object.defineProperty(w.navigator, 'gpu', { configurable: true, value: { requestAdapter: async () => ({ info: { vendor: '', architecture: '', description: gpuName }, limits: {} }) } });
  }
  try { Object.defineProperty(w.navigator, 'hardwareConcurrency', { configurable: true, value: require('os').cpus().length }); } catch (e) { /* fixed */ }
}

async function openPage(file, opts = {}) {
  const { kernels, label, adapterName, onLog, verbose } = opts;
  const vc = new VirtualConsole(); const errors = [];
  vc.on('jsdomError', (e) => { errors.push(String(e && (e.detail && e.detail.stack || e.stack || e.message) || e)); if (verbose) console.error('[page error]', errors[errors.length - 1].split('\n').slice(0, 3).join(' | ')); });
  vc.on('error', (...a) => { if (verbose) console.error('[page]', a.map(String).join(' ').slice(0, 300)); });
  const html = fs.readFileSync(file, 'utf8');
  const dom = new JSDOM(html, { runScripts: 'dangerously', pretendToBeVisual: true, url: 'https://sextant.local/' + path.basename(file), virtualConsole: vc,
    beforeParse(w) { stubs(w, kernels ? `${label} · ${adapterName}` : null); } });
  const w = dom.window;
  const t0 = Date.now();
  while (!w.__sxBridge) { if (Date.now() - t0 > 120000) throw new Error(path.basename(file) + ' did not start' + (errors.length ? ': ' + errors[0].split('\n')[0] : '')); await new Promise((r) => setTimeout(r, 100)); }
  if (kernels) {
    useRealm(w);
    if (w.MR && w.MR.createGPUBackend) { const B = mrBackend(kernels, label, adapterName, w.MR.ccOfF); w.MR.createGPUBackend = async () => B; }
    if (w.RF && w.RF.makeGPU) { w.RF.requestGPU = async () => ({ device: { kernels: true }, adapterName }); w.RF.makeGPU = rfMakeGPU(kernels, label, adapterName, w); }
  }
  // follow the page's log panel
  if (onLog) {
    let seen = 0;
    const el = w.document.getElementById('log');
    const tick = () => { if (!el) return; const t = el.textContent; if (t.length < seen) seen = 0; if (t.length > seen) { const add = t.slice(seen); const cut = add.lastIndexOf('\n'); if (cut >= 0) { onLog(add.slice(0, cut)); seen += cut + 1; } } };
    const iv = setInterval(tick, 400); iv.unref && iv.unref();
    w.__flushLog = () => { tick(); if (el && el.textContent.length > seen) { onLog(el.textContent.slice(seen)); seen = el.textContent.length; } };
  }
  return { window: w, bridge: w.__sxBridge, errors, close() { try { w.close(); } catch (e) { /* closed */ } } };
}

module.exports = { openPage };
