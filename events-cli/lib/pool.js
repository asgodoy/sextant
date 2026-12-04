const { Worker } = require('worker_threads');
const path = require('path');
class Pool {
  constructor(n) { this.n = n; this.workers = []; this.idle = []; this.queue = []; this.cb = new Map(); this.seq = 0;
    for (let i = 0; i < n; i++) { const w = new Worker(path.join(__dirname, 'worker.js')); w.on('message', (m) => this._done(w, m)); w.on('error', (e) => { console.error('worker error', e); }); this.workers.push(w); this.idle.push(w); } }
  run(job, transfer) { return new Promise((res, rej) => { this.queue.push({ job, transfer, res, rej }); this._pump(); }); }
  _pump() { while (this.idle.length && this.queue.length) { const w = this.idle.pop(), t = this.queue.shift(), id = ++this.seq; this.cb.set(id, t); w.postMessage({ id, job: t.job }, t.transfer || []); } }
  _done(w, m) { const t = this.cb.get(m.id); this.cb.delete(m.id); this.idle.push(w); this._pump(); if (m.ok) t.res(m.res); else t.rej(new Error(m.error)); }
  close() { for (const w of this.workers) w.terminate(); }
}
module.exports = { Pool };
