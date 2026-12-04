'use strict';
/* Every native kernel against the pages' own CPU reference, on small random problems. Run after building on a new
 * machine: `sextant selftest`. */
const path = require('path');
const { openPage } = require('./headless');
const { mrBackend, rfMakeGPU, useRealm, OP } = require('./kernels');

module.exports = async function selftest(kr, ROOT, say) {
  const K = kr.K; let bad = 0;
  let seed = 12345; const rnd = () => { seed = (seed * 1664525 + 1013904223) >>> 0; return seed / 4294967296; };
  const report = (name, a, b, tol) => {
    let d = 0, m = 0; for (let i = 0; i < a.length; i++) { d = Math.max(d, Math.abs(a[i] - b[i])); m = Math.max(m, Math.abs(b[i])); }
    const rel = d / (m || 1), ok = a.length === b.length && rel <= tol; if (!ok) bad++;
    say(`  ${ok ? 'ok  ' : 'FAIL'} ${name.padEnd(34)} ${String(a.length).padStart(7)} values · max |Δ| ${d.toExponential(2)} (${(100 * rel).toExponential(1)}% of max ${m.toPrecision(3)})`);
  };
  // ---------------- MR
  const pm = await openPage(path.join(ROOT, 'pages', 'mr.html'), {}); const w = pm.window, MR = w.MR; useRealm(w);
  const F32 = w.Float32Array, C = MR.CPUBackend, B = mrBackend(K, kr.label, kr.adapterName);
  const na = 60, xyzw = new F32(4 * na); for (let i = 0; i < na; i++) { xyzw[4 * i] = 20 * (rnd() - 0.5); xyzw[4 * i + 1] = 20 * (rnd() - 0.5); xyzw[4 * i + 2] = 20 * (rnd() - 0.5); xyzw[4 * i + 3] = 6 + 2 * rnd(); }
  const model = { natoms: na, xyzw };
  const spec = { n: 25, dq: 0.02, c: 12, qmax: 0.22 };
  const gC = await C.intensityGrid(model, spec), gK = await B.intensityGrid(model, spec);
  const gbuf = await K.call(OP.GET, [], [gK.kid]); report('intensity grid (|Fm|²)', new Float32Array(gbuf.buffer, gbuf.byteOffset, gbuf.byteLength / 4), gC.data, 2e-4);
  const nr = 300, nU = 4, nOps = 4;
  const pRF = new F32(nr * nU * 4), pAll = new F32(nr * nOps * 4), aAll = new F32(nr * nOps * 4), rd = new F32(nr * 4);
  let sw = 0, swy = 0, swyy = 0;
  for (let r = 0; r < nr; r++) {
    for (let k = 0; k < nU; k++) { const o = (r * nU + k) * 4; for (let a = 0; a < 3; a++) pRF[o + a] = 0.3 * (rnd() - 0.5); }
    for (let k = 0; k < nOps; k++) { const o = (r * nOps + k) * 4; for (let a = 0; a < 3; a++) { pAll[o + a] = 0.3 * (rnd() - 0.5); aAll[o + a] = Math.round(30 * (rnd() - 0.5)); } pAll[o + 3] = rnd(); }
    const y = rnd() * 3, wt = 0.5 + rnd(); rd[4 * r] = y; rd[4 * r + 1] = wt; rd[4 * r + 2] = 1e-3 * (0.5 + rnd()); sw += wt; swy += wt * y; swyy += wt * y * y;
  }
  const refl = { nr, nU, nOps, pRF, pAll, aAll, rd, sw, swy, swyy };
  const nq = 500, quats = new F32(4 * nq), qlist = [];
  for (let i = 0; i < nq; i++) { const q = [rnd() - 0.5, rnd() - 0.5, rnd() - 0.5, rnd() - 0.5], n = Math.hypot(...q); qlist.push(q.map((x) => x / n)); quats.set(qlist[i], 4 * i); }
  // the CPU reference reads grid.data; the kernels read the grid kept on the device: both from the same model
  report('rotation function', await B.rotationScores(gK, refl, quats), await C.rotationScores(gC, refl, quats), 2e-3);
  const q0 = [qlist[0][3], qlist[0][0], qlist[0][1], qlist[0][2]]; // w, x, y, z
  const sfC = await C.modelSF(model, refl, q0), sfK = await B.modelSF(model, refl, q0);
  report('model structure factors', sfK, sfC, 2e-4);
  const ff = new F32(2 * nr); for (let i = 0; i < 2 * nr; i++) ff[i] = 40 * (rnd() - 0.5);
  const box = { count: [5, 6, 7], full: [10, 12, 14] };
  report('translation function', await B.translationScores(refl, sfC, ff, box), await C.translationScores(refl, sfC, ff, box), 2e-3);
  report('translation function (no fixed part)', await B.translationScores(refl, sfC, null, box), await C.translationScores(refl, sfC, null, box), 2e-3);
  const poses = []; for (let i = 0; i < 24; i++) { const q = qlist[i % 3]; poses.push({ q: [q[3], q[0], q[1], q[2]], t: [rnd(), rnd(), rnd()] }); }
  report('pose scores', await B.poseScores(model, refl, poses, ff), await C.poseScores(model, refl, poses, ff), 2e-3);
  const nel = 3, hs = new F32(4 * nr), at = new F32(4 * na), el = new w.Uint32Array(na), fe = new F32(nr * nel);
  for (let r = 0; r < nr; r++) { hs[4 * r] = Math.round(20 * (rnd() - 0.5)); hs[4 * r + 1] = Math.round(20 * (rnd() - 0.5)); hs[4 * r + 2] = Math.round(20 * (rnd() - 0.5)); hs[4 * r + 3] = 0.25 * rnd(); for (let e = 0; e < nel; e++) fe[r * nel + e] = 3 + 5 * rnd(); }
  for (let i = 0; i < na; i++) { at[4 * i] = rnd(); at[4 * i + 1] = rnd(); at[4 * i + 2] = rnd(); at[4 * i + 3] = 10 + 30 * rnd(); el[i] = Math.floor(nel * rnd()); }
  report('F-calc (form factors, B)', await B.fcalc(hs, at, el, fe, nel), await C.fcalc(hs, at, el, fe, nel), 2e-4);
  pm.close();
  // ---------------- Refine
  const pr = await openPage(path.join(ROOT, 'pages', 'refine.html'), {}); const v = pr.window, RF = v.RF; useRealm(v);
  const cell = v.MR.makeCell([41.2, 55.7, 63.1, 90, 90, 90]);
  const ops = [[1, 1, 1, 0, 0, 0], [-1, -1, 1, 0.5, 0, 0.5], [-1, 1, -1, 0, 0.5, 0.5], [1, -1, -1, 0.5, 0.5, 0]].map((o) => ({ R: [o[0], 0, 0, 0, o[1], 0, 0, 0, o[2]], t: [o[3], o[4], o[5]] }));
  const N = 400, hkl = new v.Int32Array(3 * N), s2 = new v.Float64Array(N), MT = v.MR.M3.T(cell.M);
  for (let r = 0; r < N; r++) { const h = [Math.round(24 * (rnd() - 0.5)), Math.round(30 * (rnd() - 0.5)), Math.round(34 * (rnd() - 0.5))]; if (!h[0] && !h[1] && !h[2]) h[0] = 1; hkl.set(h, 3 * r); const q = v.MR.M3.vec(MT, h); s2[r] = q[0] * q[0] + q[1] * q[1] + q[2] * q[2]; }
  const data = { cell, ops, n: N, hkl, s2 };
  const elements = ['C', 'N', 'O', 'S'], n2 = 80, elIdx = new v.Int32Array(n2), frac = new v.Float64Array(3 * n2), Ua = new v.Float64Array(6 * n2), occ = new v.Float64Array(n2), aniso = new v.Uint8Array(n2);
  for (let i = 0; i < n2; i++) {
    elIdx[i] = Math.floor(4 * rnd()); frac.set([rnd() * 1.4 - 0.2, rnd(), rnd()], 3 * i); occ[i] = i % 11 === 0 ? 0 : i % 7 === 0 ? 0.5 : 1; aniso[i] = i % 3 === 0 ? 1 : 0;
    const u = 0.15 + 0.4 * rnd(); Ua.set(aniso[i] ? [u, u * 1.3, u * 0.8, 0.05 * (rnd() - 0.5), 0.05 * (rnd() - 0.5), 0.05 * (rnd() - 0.5)] : [u, u, u, 0, 0, 0], 6 * i);
  }
  const cpu = RF.makeCPU(data, elements, elIdx), gpu = await rfMakeGPU(K, kr.label, kr.adapterName, v)(data, elements, elIdx);
  report('Refine: structure factors', await gpu.fcalc(frac, Ua, occ, aniso), await cpu.fcalc(frac, Ua, occ, aniso), 2e-4);
  const G = new v.Float64Array(2 * N); for (let i = 0; i < 2 * N; i++) G[i] = i % 13 === 0 ? 0 : rnd() - 0.5;
  const a = await gpu.gradient(frac, Ua, occ, aniso, G), b = await cpu.gradient(frac, Ua, occ, aniso, G);
  report('Refine: gradient, coordinates', a.gx, b.gx, 5e-4); report('Refine: gradient, ADPs', a.gU, b.gU, 5e-4); report('Refine: gradient, occupancy', a.go, b.go, 5e-4);
  gpu.destroy(); pr.close();
  say(bad ? `${bad} kernel${bad > 1 ? 's' : ''} disagree with the reference.` : 'All kernels agree with the CPU reference.');
  return bad ? 1 : 0;
};
