'use strict';
/* Client of the native kernel server (native/sextant-cuda, or native/sextant-host without a GPU) and the two backends
 * built on it: the molecular-replacement backend (same six methods as MR.CPUBackend / the WebGPU one) and the
 * refinement backend (same interface as RF.makeGPU). The engines themselves are untouched. */
const { spawn, spawnSync } = require('child_process');
const fs = require('fs');
const path = require('path');

const OP = { INFO: 1, PUT: 2, FREE: 3, GET: 4, GRID: 10, ROT: 11, SF: 12, TF: 13, POSE: 14, FC: 15, RFFC: 20, RFGRAD: 21 };
const NATIVE = path.join(__dirname, '..', 'native');

function findBinary(kind) {
  const names = kind === 'cuda' ? ['sextant-cuda'] : kind === 'host' ? ['sextant-host'] : ['sextant-cuda', 'sextant-host'];
  for (const n of names) {
    const p = process.env.SEXTANT_KERNELS && kind !== 'host' && n === 'sextant-cuda' ? process.env.SEXTANT_KERNELS : path.join(NATIVE, n);
    if (!fs.existsSync(p)) continue;
    const r = spawnSync(p, ['--info'], { encoding: 'utf8' });
    if (r.status === 0) return { path: p, info: r.stdout.trim() };
    if (kind) throw new Error(`${n} is built but does not start: ${(r.stderr || r.stdout || '').trim() || 'exit ' + r.status}`);
  }
  return null;
}

class KernelServer {
  constructor(bin, args) {
    this.bin = bin; this.queue = []; this.chunks = []; this.have = 0; this.nextId = 1; this.dead = null;
    this.cache = new WeakMap(); // typed array -> buffer id on the device
    this.proc = spawn(bin, args || [], { stdio: ['pipe', 'pipe', 'inherit'] });
    this.proc.stdout.on('data', (c) => { this.chunks.push(c); this.have += c.length; this._drain(); });
    const die = (why) => { if (this.dead) return; this.dead = why; for (const q of this.queue.splice(0)) q.reject(new Error(why)); };
    this.proc.on('exit', (code, sig) => die(`the kernel server stopped (${sig || 'exit ' + code})`));
    this.proc.on('error', (e) => die('the kernel server could not start: ' + e.message));
    this.proc.stdin.on('error', () => {});
  }
  _take(n) {
    const out = Buffer.allocUnsafe(n); let off = 0;
    while (off < n) {
      const c = this.chunks[0], k = Math.min(c.length, n - off);
      c.copy(out, off, 0, k); off += k;
      if (k === c.length) this.chunks.shift(); else this.chunks[0] = c.subarray(k);
    }
    this.have -= n; return out;
  }
  _drain() {
    for (;;) {
      if (!this.head) { if (this.have < 16) return; const h = this._take(16); this.head = { status: h.readUInt32LE(0), bytes: Number(h.readBigUInt64LE(8)) }; }
      if (this.have < this.head.bytes) return;
      const body = this._take(this.head.bytes), head = this.head; this.head = null;
      const q = this.queue.shift(); if (!q) continue;
      if (head.status) q.reject(new Error('kernel server: ' + body.toString('utf8'))); else q.resolve(body);
    }
  }
  call(op, nums, ids, payload) {
    if (this.dead) return Promise.reject(new Error(this.dead));
    nums = nums || []; ids = ids || [];
    const pb = payload ? payload.byteLength : 0;
    const head = Buffer.allocUnsafe(24 + 8 * nums.length + 4 * ids.length);
    head.writeUInt32LE(0x314B5853, 0); head.writeUInt32LE(op, 4); head.writeUInt32LE(nums.length, 8); head.writeUInt32LE(ids.length, 12); head.writeBigUInt64LE(BigInt(pb), 16);
    let o = 24; for (const v of nums) { head.writeDoubleLE(Number(v), o); o += 8; } for (const v of ids) { head.writeUInt32LE(v, o); o += 4; }
    const t0 = Date.now(), trace = process.env.SEXTANT_TRACE;
    return new Promise((res, reject) => {
      const resolve = !trace ? res : (b) => { const ms = Date.now() - t0; if (ms >= +trace) process.stderr.write(`      [kernel op ${op} ${ms} ms, nums ${nums.slice(0, 6).map((x) => +(+x).toPrecision(4)).join(',')}]\n`); res(b); };
      this.queue.push({ resolve, reject });
      this.proc.stdin.write(head);
      if (pb) this.proc.stdin.write(Buffer.from(payload.buffer, payload.byteOffset, payload.byteLength));
    });
  }
  async info() { return (await this.call(OP.INFO)).toString('utf8'); }
  /* upload once and remember (static data: reflections, atoms of one model) */
  async keep(arr) { let id = this.cache.get(arr); if (!id) { id = this.nextId++; await this.call(OP.PUT, [id], [], arr); this.cache.set(arr, id); } return id; }
  /* upload for one call */
  async temp(arr) { const id = this.nextId++; await this.call(OP.PUT, [id], [], arr); return id; }
  newId() { return this.nextId++; }
  free(...ids) { return this.call(OP.FREE, [], ids.filter(Boolean)).catch(() => {}); }
  close() { try { this.proc.stdin.end(); } catch (e) { /* gone */ } }
}
const isA = (a, name) => a && a.constructor && a.constructor.name === name; // arrays come from the page's realm: no instanceof
// results are handed to the page as arrays of the page's own realm (set by useRealm)
let F32 = Float32Array, F64 = Float64Array;
function useRealm(w) { F32 = w.Float32Array; F64 = w.Float64Array; }
const f32 = (buf) => { const a = new F32(buf.byteLength / 4); new Uint8Array(a.buffer).set(buf); return a; };

/* ------------------------------------------------------------------ molecular replacement */
function mrBackend(K, label, adapterName, ccOfF) {
  const TAU = 2 * Math.PI;
  async function chunked(total, chunk, fn, progress) {
    const parts = [];
    for (let off = 0; off < total; off += chunk) { parts.push(await fn(off, Math.min(chunk, total - off))); if (progress) await progress(Math.min(1, (off + chunk) / total)); }
    const out = new F32(parts.reduce((s, p) => s + p.length, 0)); let o = 0; for (const p of parts) { out.set(p, o); o += p.length; }
    return out;
  }
  return {
    name: label, adapterName,
    async intensityGrid(model, spec, progress) {
      const { n, dq, c, qmax } = spec, id = K.newId();
      await K.call(OP.GRID, [id, n, model.natoms, dq, c, qmax * qmax], [await K.keep(model.xyzw)]);
      if (progress) await progress(1);
      return { gpu: { destroy() { K.free(id); } }, kid: id, n, dq, c };
    },
    async rotationScores(grid, refl, quats, progress) {
      const nq = quats.length / 4, qb = await K.temp(quats), pb = await K.keep(refl.pRF), rb = await K.keep(refl.rd);
      const chunk = Math.max(256, Math.floor(2e9 / (refl.nr * refl.nU * 8)));
      try {
        return await chunked(nq, chunk, async (off, cnt) => f32(await K.call(OP.ROT, [off, cnt, grid.n, refl.nr, refl.nU, grid.c, 1 / grid.dq, refl.sw, refl.swy, refl.swyy], [grid.kid, pb, rb, qb])), progress);
      } finally { K.free(qb); }
    },
    async modelSF(model, refl, q) {
      const total = refl.nr * refl.nOps;
      return f32(await K.call(OP.SF, [0, 1, total, model.natoms, q[1], q[2], q[3], q[0]], [await K.keep(model.xyzw), await K.keep(refl.pAll)]));
    },
    async translationScores(refl, c, ff, box, progress) {
      const [nx, ny, nz] = box.count, total = nx * ny * nz;
      const cb = await K.temp(c), fb = await K.temp(ff || new Float32Array(refl.nr * 2)), ab = await K.keep(refl.aAll), rb = await K.keep(refl.rd);
      const chunk = Math.max(1024, Math.floor(4e9 / (refl.nr * refl.nOps)));
      try {
        return await chunked(total, chunk, async (off, cnt) => f32(await K.call(OP.TF, [off, cnt, refl.nr, refl.nOps, ny, nz, box.full[0], box.full[1], box.full[2], refl.sw, refl.swy, refl.swyy], [ab, cb, fb, rb])), progress);
      } finally { K.free(cb, fb); }
    },
    /* poses grouped by orientation: structure factors of each orientation stay on the device, the translations of
     * that orientation are then scored together */
    async poseScores(model, refl, poses, ff) {
      const out = new F32(poses.length), groups = new Map();
      poses.forEach((p, i) => { const k = p.q.join(','); if (!groups.has(k)) groups.set(k, []); groups.get(k).push(i); });
      const fb = await K.temp(ff || new Float32Array(refl.nr * 2)), ab = await K.keep(refl.aAll), rb = await K.keep(refl.rd);
      const xb = await K.keep(model.xyzw), pb = await K.keep(refl.pAll), total = refl.nr * refl.nOps;
      try {
        for (const idx of groups.values()) {
          const q = poses[idx[0]].q, sid = K.newId();
          await K.call(OP.SF, [sid, 0, total, model.natoms, q[1], q[2], q[3], q[0]], [xb, pb]);
          const tl = new Float32Array(3 * idx.length); idx.forEach((pi, j) => tl.set(poses[pi].t, 3 * j));
          const tb = await K.temp(tl);
          const s = f32(await K.call(OP.POSE, [idx.length, refl.nr, refl.nOps, refl.sw, refl.swy, refl.swyy], [ab, sid, fb, rb, tb]));
          idx.forEach((pi, j) => { out[pi] = s[j]; });
          K.free(sid, tb);
        }
      } finally { K.free(fb); }
      return out;
    },
    async fcalc(hs, atoms, el, fe, nel, progress) {
      const nr = hs.length / 4, na = atoms.length / 4;
      const hb = await K.temp(isA(hs, 'Float32Array') ? hs : Float32Array.from(hs)), ab = await K.temp(isA(atoms, 'Float32Array') ? atoms : Float32Array.from(atoms)), eb = await K.temp(isA(el, 'Uint32Array') ? el : Uint32Array.from(el)), fb = await K.temp(isA(fe, 'Float32Array') ? fe : Float32Array.from(fe));
      const chunk = Math.max(256, Math.floor(2e9 / Math.max(1, na)));
      try { return await chunked(nr, chunk, async (off, cnt) => f32(await K.call(OP.FC, [off, cnt, na, nel], [hb, ab, eb, fb])), progress); }
      finally { K.free(hb, ab, eb, fb); }
    },
    destroy() {},
  };
}

/* ------------------------------------------------------------------ refinement (interface of RF.makeGPU) */
function rfMakeGPU(K, label, adapterName, win) {
  return async function makeGPU(data, elements, elIdx) {
    const RF = win.RF, MR = win.MR;
    const ops = data.ops, nops = ops.length, N = data.n, nel = elements.length;
    if (nops > 96) throw new Error('More than 96 symmetry operators are not supported.');
    const opsArr = new Float32Array(16 * nops);
    ops.forEach((op, o) => { for (let r = 0; r < 3; r++) opsArr.set([op.R[r * 3], op.R[r * 3 + 1], op.R[r * 3 + 2], op.t[r]], (4 * o + r) * 4); });
    const hklArr = new Float32Array(4 * N);
    for (let r = 0; r < N; r++) hklArr.set([data.hkl[3 * r], data.hkl[3 * r + 1], data.hkl[3 * r + 2], data.s2[r]], 4 * r);
    const own = [await K.temp(opsArr), await K.temp(hklArr), await K.temp(Float32Array.from(RF.elementTable(data, elements)))];
    const MT = Array.from(MR.M3.T(data.cell.M));
    let na = 0, atomIds = [];
    async function upload(frac, Ua, occ, aniso) {
      const n = occ.length; na = n;
      const x0 = new Float32Array(4 * n), x1 = new Float32Array(4 * n), x2 = new Float32Array(4 * n);
      for (let i = 0; i < n; i++) {
        // fractional coordinates wrapped into [0,1) to keep the float phases accurate
        x0[4 * i] = frac[3 * i] - Math.floor(frac[3 * i]); x0[4 * i + 1] = frac[3 * i + 1] - Math.floor(frac[3 * i + 1]); x0[4 * i + 2] = frac[3 * i + 2] - Math.floor(frac[3 * i + 2]);
        x0[4 * i + 3] = occ[i];
        x1[4 * i] = Ua[6 * i]; x1[4 * i + 1] = Ua[6 * i + 1]; x1[4 * i + 2] = Ua[6 * i + 2]; x1[4 * i + 3] = Ua[6 * i + 3];
        x2[4 * i] = Ua[6 * i + 4]; x2[4 * i + 1] = Ua[6 * i + 5]; x2[4 * i + 2] = elIdx[i]; x2[4 * i + 3] = aniso[i];
      }
      if (atomIds.length) K.free(...atomIds);
      atomIds = [await K.temp(x0), await K.temp(x1), await K.temp(x2)];
    }
    return {
      name: label, adapterName, device: { kernels: true },
      async fcalc(frac, Ua, occ, aniso) {
        await upload(frac, Ua, occ, aniso);
        const f = f32(await K.call(OP.RFFC, [0, N, N, na, nops, nel, ...MT], [own[0], own[1], ...atomIds, own[2]]));
        return F64.from(f);
      },
      async gradient(frac, Ua, occ, aniso, G) {
        await upload(frac, Ua, occ, aniso);
        const gb = await K.temp(Float32Array.from(G));
        let o;
        try { o = f32(await K.call(OP.RFGRAD, [0, na, N, na, nops, nel, ...MT], [own[0], own[1], ...atomIds, own[2], gb])); } finally { K.free(gb); }
        const gx = new F64(3 * na), gU = new F64(6 * na), go = new F64(na);
        for (let i = 0; i < na; i++) {
          gx[3 * i] = o[12 * i]; gx[3 * i + 1] = o[12 * i + 1]; gx[3 * i + 2] = o[12 * i + 2]; go[i] = o[12 * i + 3];
          gU[6 * i] = o[12 * i + 4]; gU[6 * i + 1] = o[12 * i + 5]; gU[6 * i + 2] = o[12 * i + 6]; gU[6 * i + 3] = o[12 * i + 7];
          gU[6 * i + 4] = o[12 * i + 8]; gU[6 * i + 5] = o[12 * i + 9];
        }
        return { gx, gU, go };
      },
      destroy() { K.free(...own, ...atomIds); atomIds = []; },
    };
  };
}

module.exports = { KernelServer, findBinary, mrBackend, rfMakeGPU, useRealm, OP };
