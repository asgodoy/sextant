/* Sextant MR — núcleo de substituição molecular (molecular replacement)
 * Echo Life Sciences — roda no navegador; cálculos pesados em WebGPU com fallback em CPU.
 *
 * Abordagem (resumo):
 *  - Dados normalizados em E² (bins de resolução, fator epsilon).
 *  - Peso por reflexão w = D², D = exp(-(2π²/3)·rms²·s²) (rms estimado da identidade, Chothia-Lesk).
 *  - Função de rotação: correlação ponderada entre E²obs e Σ_k |Fm(Rᵀ·Mᵀ·Skᵀ·h)|² (soma incoerente
 *    sobre operadores), com |Fm|² pré-calculado numa grade recíproca cartesiana e interpolado.
 *    Amostragem uniforme de SO(3) por espirais super-Fibonacci.
 *  - Função de translação: CC exato (força bruta) entre |F(t)|²/ε e E²obs numa grade da cela,
 *    incluindo a contribuição de cópias já posicionadas.
 *  - Checagem de empacotamento (CA–CA) e refinamento de corpo rígido por busca em padrão.
 */
(function (root) {
'use strict';
const MR_VERSION = '0.1.2.0'; // bump on every change
const TAU = Math.PI * 2;
const D2R = Math.PI / 180;

// ------------------------------------------------------------------ álgebra 3x3 (row-major)
const M3 = {
  I() { return [1, 0, 0, 0, 1, 0, 0, 0, 1]; },
  mul(A, B) {
    const C = new Array(9);
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++)
      C[i * 3 + j] = A[i * 3] * B[j] + A[i * 3 + 1] * B[3 + j] + A[i * 3 + 2] * B[6 + j];
    return C;
  },
  vec(A, v) {
    return [A[0] * v[0] + A[1] * v[1] + A[2] * v[2],
            A[3] * v[0] + A[4] * v[1] + A[5] * v[2],
            A[6] * v[0] + A[7] * v[1] + A[8] * v[2]];
  },
  T(A) { return [A[0], A[3], A[6], A[1], A[4], A[7], A[2], A[5], A[8]]; },
  det(A) {
    return A[0] * (A[4] * A[8] - A[5] * A[7]) - A[1] * (A[3] * A[8] - A[5] * A[6]) + A[2] * (A[3] * A[7] - A[4] * A[6]);
  },
  inv(A) {
    const d = M3.det(A);
    return [
      (A[4] * A[8] - A[5] * A[7]) / d, (A[2] * A[7] - A[1] * A[8]) / d, (A[1] * A[5] - A[2] * A[4]) / d,
      (A[5] * A[6] - A[3] * A[8]) / d, (A[0] * A[8] - A[2] * A[6]) / d, (A[2] * A[3] - A[0] * A[5]) / d,
      (A[3] * A[7] - A[4] * A[6]) / d, (A[1] * A[6] - A[0] * A[7]) / d, (A[0] * A[4] - A[1] * A[3]) / d];
  },
};

function quatToMat(q) { // q = [w,x,y,z]
  const [w, x, y, z] = q;
  return [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y),
          2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x),
          2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)];
}
function matToQuat(R) {
  const tr = R[0] + R[4] + R[8];
  let w, x, y, z;
  if (tr > 0) {
    const s = Math.sqrt(tr + 1) * 2; w = 0.25 * s;
    x = (R[7] - R[5]) / s; y = (R[2] - R[6]) / s; z = (R[3] - R[1]) / s;
  } else if (R[0] > R[4] && R[0] > R[8]) {
    const s = Math.sqrt(1 + R[0] - R[4] - R[8]) * 2;
    w = (R[7] - R[5]) / s; x = 0.25 * s; y = (R[1] + R[3]) / s; z = (R[2] + R[6]) / s;
  } else if (R[4] > R[8]) {
    const s = Math.sqrt(1 + R[4] - R[0] - R[8]) * 2;
    w = (R[2] - R[6]) / s; x = (R[1] + R[3]) / s; y = 0.25 * s; z = (R[5] + R[7]) / s;
  } else {
    const s = Math.sqrt(1 + R[8] - R[0] - R[4]) * 2;
    w = (R[3] - R[1]) / s; x = (R[2] + R[6]) / s; y = (R[5] + R[7]) / s; z = 0.25 * s;
  }
  const n = Math.hypot(w, x, y, z);
  return [w / n, x / n, y / n, z / n];
}
function rotAngle(R1, R2) { // ângulo de R1ᵀR2 (graus)
  let tr = 0; for (let i = 0; i < 9; i++) tr += R1[i] * R2[i];
  return Math.acos(Math.max(-1, Math.min(1, (tr - 1) / 2))) / D2R;
}
function axisRot(axis, deg) {
  const c = Math.cos(deg * D2R), s = Math.sin(deg * D2R);
  if (axis === 0) return [1, 0, 0, 0, c, -s, 0, s, c];
  if (axis === 1) return [c, 0, s, 0, 1, 0, -s, 0, c];
  return [c, -s, 0, s, c, 0, 0, 0, 1];
}
function matToEulerZYZ(R) { // convenção cristalográfica (α, β, γ) em graus
  const b = Math.acos(Math.max(-1, Math.min(1, R[8])));
  let a, g;
  if (Math.abs(Math.sin(b)) > 1e-6) { a = Math.atan2(R[5], R[2]); g = Math.atan2(R[7], -R[6]); }
  else { a = Math.atan2(R[3], R[0]); g = 0; }
  const f = (x) => ((x / D2R) % 360 + 360) % 360;
  return [f(a), b / D2R, f(g)];
}
function randomQuat(rng) {
  const u1 = rng(), u2 = rng(), u3 = rng();
  const a = Math.sqrt(1 - u1), b = Math.sqrt(u1);
  return [a * Math.sin(TAU * u2), a * Math.cos(TAU * u2), b * Math.sin(TAU * u3), b * Math.cos(TAU * u3)];
}
function mulberry32(seed) {
  let t = seed >>> 0;
  return function () {
    t += 0x6D2B79F5; let r = Math.imul(t ^ (t >>> 15), 1 | t);
    r ^= r + Math.imul(r ^ (r >>> 7), 61 | r);
    return ((r ^ (r >>> 14)) >>> 0) / 4294967296;
  };
}
function gauss(rng) { return Math.sqrt(-2 * Math.log(rng() + 1e-12)) * Math.cos(TAU * rng()); }

// ------------------------------------------------------------------ cela e simetria
function makeCell(p) {
  const [a, b, c, al, be, ga] = p.map(Number);
  const ca = Math.cos(al * D2R), cb = Math.cos(be * D2R), cg = Math.cos(ga * D2R), sg = Math.sin(ga * D2R);
  const volume = a * b * c * Math.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg);
  const O = [a, b * cg, c * cb, 0, b * sg, c * (ca - cb * cg) / sg, 0, 0, volume / (a * b * sg)];
  return { params: [a, b, c, al, be, ga], O, M: M3.inv(O), volume };
}

function parseFrac(s) {
  if (s === '' || s === undefined) return 1;
  if (s.includes('/')) { const [n, d] = s.split('/'); return Number(n) / Number(d); }
  return Number(s);
}
function parseSymop(str) {
  const parts = str.toUpperCase().replace(/\s+/g, '').split(',');
  if (parts.length !== 3) throw new Error('Invalid symmetry operator: ' + str);
  const R = [0, 0, 0, 0, 0, 0, 0, 0, 0], t = [0, 0, 0];
  for (let i = 0; i < 3; i++) {
    const terms = parts[i].match(/[+-]?[^+-]+/g) || [];
    for (let term of terms) {
      let sign = 1;
      if (term[0] === '+') term = term.slice(1); else if (term[0] === '-') { sign = -1; term = term.slice(1); }
      const m = term.match(/^(.*?)\*?([XYZ])$/) || term.match(/^([XYZ])\*?(.*)$/);
      if (m && /[XYZ]/.test(term)) {
        const axisChar = /[XYZ]/.exec(term)[0];
        const coef = term.replace(axisChar, '').replace('*', '');
        R[i * 3 + 'XYZ'.indexOf(axisChar)] += sign * parseFrac(coef);
      } else {
        t[i] += sign * parseFrac(term);
      }
    }
  }
  return { R, t, text: str };
}

function symmetryInfo(ops, cell) {
  // rotações únicas (para a função de rotação) e versões cartesianas O·S·M
  const uniq = [];
  for (const op of ops) {
    if (!uniq.some((u) => u.R.every((v, i) => Math.abs(v - op.R[i]) < 1e-6))) uniq.push(op);
  }
  const cart = uniq.map((op) => M3.mul(M3.mul(cell.O, op.R), cell.M));
  return { ops, uniq, cart, nOps: ops.length, nCentering: ops.length / uniq.length };
}

// ------------------------------------------------------------------ MTZ
function parseMTZ(buf) {
  const u8 = new Uint8Array(buf);
  const dv = new DataView(buf);
  const magic = String.fromCharCode(u8[0], u8[1], u8[2], u8[3]);
  if (magic !== 'MTZ ') throw new Error('This file does not look like an MTZ (missing MTZ signature).');
  let le = (u8[8] >> 4) !== 1;
  const tryPtr = (little) => {
    let p = dv.getInt32(4, little);
    if (p === -1) p = Number(dv.getBigInt64(12, little));
    const off = (p - 1) * 4;
    return off >= 80 && off < buf.byteLength ? off : -1;
  };
  let hstart = tryPtr(le);
  if (hstart < 0) { le = !le; hstart = tryPtr(le); }
  if (hstart < 0) throw new Error('MTZ header not found.');
  let text = '';
  for (let i = hstart; i < u8.length; i++) text += String.fromCharCode(u8[i]);
  const out = { columns: [], symops: [], cell: null, dcells: {}, datasets: {}, spgName: '', spgNumber: 0, title: '', valm: NaN, ncol: 0, nref: 0, wavelength: null };
  for (let o = 0; o + 3 <= text.length; o += 80) {
    const rec = text.substr(o, 80);
    const key = rec.slice(0, 4).toUpperCase();
    const rest = rec.replace(/^\s*\S+/, '').trim();
    if (key === 'END ' || rec.trim() === 'END') break;
    if (key === 'NCOL') { const f = rest.split(/\s+/).map(Number); out.ncol = f[0]; out.nref = f[1]; }
    else if (key === 'CELL') out.cell = rest.split(/\s+/).slice(0, 6).map(Number);
    else if (key === 'DCEL') { const f = rest.split(/\s+/); out.dcells[f[0]] = f.slice(1, 7).map(Number); }
    else if (key === 'DATA') { const f = rest.split(/\s+/); (out.datasets[f[0]] = out.datasets[f[0]] || {}).name = f.slice(1).join(' '); }
    else if (key === 'DWAV') { const f = rest.split(/\s+/); (out.datasets[f[0]] = out.datasets[f[0]] || {}).wavelength = Number(f[1]); }
    else if (key === 'SYMM') out.symops.push(parseSymop(rest));
    else if (key === 'SYMI') {
      out.syminf = rec.trimEnd();
      const q = rest.match(/'([^']*)'/); if (q) out.spgName = q[1].trim();
      const f = rest.split(/\s+/); out.spgNumber = Number(f[3]) || 0;
    }
    else if (key === 'VALM') { const v = rest.split(/\s+/)[0]; out.valm = v.toUpperCase() === 'NAN' ? NaN : Number(v); }
    else if (key === 'TITL') out.title = rec.slice(5).trim();
    else if (key === 'COLU') {
      const f = rest.split(/\s+/);
      out.columns.push({ label: f[0], type: f[1], min: Number(f[2]), max: Number(f[3]), dataset: f[4] || '0' });
    }
  }
  // the real X-ray wavelength, when the file records one (placeholder datasets such as HKL_base are skipped)
  { const w = Object.values(out.datasets).find((d) => d.wavelength > 0.3 && d.wavelength < 5 && !/^(echo|HKL_base)$/i.test(d.name || '')); out.wavelength = w ? w.wavelength : null; }
  if (!out.cell) { const k = Object.keys(out.dcells).find((k) => out.dcells[k][0] > 0); if (k) out.cell = out.dcells[k]; }
  if (!out.cell) throw new Error('No unit cell found in the MTZ.');
  if (!out.symops.length) throw new Error('No symmetry operators (SYMM records) found in the MTZ.');
  const { ncol, nref } = out;
  const data = new Float32Array(ncol * nref);
  for (let i = 0; i < ncol * nref; i++) data[i] = dv.getFloat32(80 + 4 * i, le);
  if (!isNaN(out.valm)) for (let i = 0; i < data.length; i++) if (data[i] === out.valm) data[i] = NaN;
  out.data = data;
  return out;
}

function mtzColumnChoices(mtz) {
  const cols = mtz.columns, res = [];
  for (let i = 0; i < cols.length; i++) {
    const t = cols[i].type;
    if (t !== 'J' && t !== 'F') continue;
    let sig = -1;
    if (i + 1 < cols.length && cols[i + 1].type === 'Q') sig = i + 1;
    res.push({ index: i, sigIndex: sig, label: cols[i].label, sigLabel: sig >= 0 ? cols[sig].label : '', intensity: t === 'J' });
  }
  res.sort((a, b) => (b.intensity - a.intensity));
  return res;
}

function mtzToData(mtz, choice) {
  const ih = mtz.columns.findIndex((c) => c.type === 'H');
  if (ih < 0) throw new Error('H K L columns not found.');
  const n = mtz.nref, nc = mtz.ncol;
  const hkl = new Int32Array(n * 3), I = new Float32Array(n), sig = new Float32Array(n);
  let m = 0;
  for (let r = 0; r < n; r++) {
    const v = mtz.data[r * nc + choice.index];
    if (!isFinite(v)) continue;
    hkl[m * 3] = Math.round(mtz.data[r * nc + ih]);
    hkl[m * 3 + 1] = Math.round(mtz.data[r * nc + ih + 1]);
    hkl[m * 3 + 2] = Math.round(mtz.data[r * nc + ih + 2]);
    const s = choice.sigIndex >= 0 ? mtz.data[r * nc + choice.sigIndex] : 0;
    if (choice.intensity) { I[m] = v; sig[m] = s; } else { I[m] = v * v; sig[m] = 2 * Math.abs(v) * (s || 0); }
    m++;
  }
  return {
    cell: makeCell(mtz.cell), ops: mtz.symops, spgName: mtz.spgName || 'P 1',
    hkl: hkl.subarray(0, m * 3), I: I.subarray(0, m), sig: sig.subarray(0, m), n: m,
    source: choice.label,
  };
}

// space-group number and point group for SYMINF when the input MTZ has none (common protein space groups)
const SPG_INFO = {
  'P 1': [1, 'PG1'], 'P 1 2 1': [3, 'PG2'], 'P 1 21 1': [4, 'PG2'], 'C 1 2 1': [5, 'PG2'], 'P 2 2 2': [16, 'PG222'], 'P 2 2 21': [17, 'PG222'],
  'P 21 21 2': [18, 'PG222'], 'P 21 21 21': [19, 'PG222'], 'C 2 2 21': [20, 'PG222'], 'C 2 2 2': [21, 'PG222'], 'F 2 2 2': [22, 'PG222'],
  'I 2 2 2': [23, 'PG222'], 'I 21 21 21': [24, 'PG222'], 'P 4': [75, 'PG4'], 'P 41': [76, 'PG4'], 'P 42': [77, 'PG4'], 'P 43': [78, 'PG4'],
  'I 4': [79, 'PG4'], 'I 41': [80, 'PG4'], 'P 4 2 2': [89, 'PG422'], 'P 4 21 2': [90, 'PG422'], 'P 41 2 2': [91, 'PG422'], 'P 41 21 2': [92, 'PG422'],
  'P 42 2 2': [93, 'PG422'], 'P 42 21 2': [94, 'PG422'], 'P 43 2 2': [95, 'PG422'], 'P 43 21 2': [96, 'PG422'], 'I 4 2 2': [97, 'PG422'],
  'I 41 2 2': [98, 'PG422'], 'P 3': [143, 'PG3'], 'P 31': [144, 'PG3'], 'P 32': [145, 'PG3'], 'R 3': [146, 'PG3'], 'H 3': [146, 'PG3'],
  'P 3 1 2': [149, 'PG312'], 'P 3 2 1': [150, 'PG321'], 'P 31 1 2': [151, 'PG312'], 'P 31 2 1': [152, 'PG321'], 'P 32 1 2': [153, 'PG312'],
  'P 32 2 1': [154, 'PG321'], 'R 3 2': [155, 'PG32'], 'H 3 2': [155, 'PG32'], 'P 6': [168, 'PG6'], 'P 61': [169, 'PG6'], 'P 65': [170, 'PG6'],
  'P 62': [171, 'PG6'], 'P 64': [172, 'PG6'], 'P 63': [173, 'PG6'], 'P 6 2 2': [177, 'PG622'], 'P 61 2 2': [178, 'PG622'], 'P 65 2 2': [179, 'PG622'],
  'P 62 2 2': [180, 'PG622'], 'P 64 2 2': [181, 'PG622'], 'P 63 2 2': [182, 'PG622'], 'P 2 3': [195, 'PG23'], 'F 2 3': [196, 'PG23'],
  'I 2 3': [197, 'PG23'], 'P 21 3': [198, 'PG23'], 'I 21 3': [199, 'PG23'], 'P 4 3 2': [207, 'PG432'], 'P 42 3 2': [208, 'PG432'],
  'F 4 3 2': [209, 'PG432'], 'F 41 3 2': [210, 'PG432'], 'I 4 3 2': [211, 'PG432'], 'P 43 3 2': [212, 'PG432'], 'P 41 3 2': [213, 'PG432'], 'I 41 3 2': [214, 'PG432'],
};
function writeMTZ({ cell, symops, spgName, spgNumber, columns, title, syminf, wavelength }) {
  symops = symops.map((op) => (typeof op === 'string' ? op : op.text));
  const ncol = columns.length, nref = columns[0].data.length;
  const recs = [];
  const pad = (s) => (s + ' '.repeat(80)).slice(0, 80);
  recs.push(pad('VERS MTZ:V1.1'));
  recs.push(pad('TITLE ' + (title || 'Sextant MR')));
  recs.push(pad(`NCOL ${String(ncol).padStart(8)} ${String(nref).padStart(12)} ${String(0).padStart(8)}`));
  recs.push(pad('CELL ' + cell.map((v) => v.toFixed(4).padStart(10)).join('')));
  recs.push(pad('SORT    0   0   0   0   0'));
  const lat = spgName.trim()[0];
  const known = SPG_INFO[spgName.replace(/\s+/g, ' ').trim()];
  if (!spgNumber && known) spgNumber = known[0];
  const nPrim = symops.length / ({ P: 1, A: 2, B: 2, C: 2, I: 2, F: 4, R: 3, H: 3 }[lat] || 1);
  const pg = known ? known[1] : 'PG1';
  recs.push(pad(syminf || `SYMINF ${String(symops.length).padStart(3)} ${String(nPrim).padStart(3)} ${lat} ${String(spgNumber || 0).padStart(5)} '${spgName}' '${pg}'`));
  for (const s of symops) recs.push(pad('SYMM ' + s.toUpperCase()));
  let dmin = 1e9, dmax = 0;
  const rc = makeCell(cell);
  const MT = M3.T(rc.M);
  for (let r = 0; r < nref; r++) {
    const q = M3.vec(MT, [columns[0].data[r], columns[1].data[r], columns[2].data[r]]);
    const s2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
    if (s2 > 0) { dmin = Math.min(dmin, s2); dmax = Math.max(dmax, s2); }
  }
  recs.push(pad(`RESO ${dmin.toFixed(6)} ${dmax.toFixed(6)}`));
  recs.push(pad('VALM NAN'));
  for (const c of columns) {
    let mn = Infinity, mx = -Infinity;
    for (const v of c.data) if (isFinite(v)) { mn = Math.min(mn, v); mx = Math.max(mx, v); }
    if (!isFinite(mn) || !isFinite(mx)) { mn = 0; mx = 0; }
    recs.push(pad(`COLUMN ${c.label.padEnd(30)} ${c.type} ${mn.toFixed(4).padStart(17)} ${mx.toFixed(4).padStart(17)} ${c.type === 'H' ? 0 : 1}`));
  }
  recs.push(pad('NDIF        2'));
  recs.push(pad('PROJECT       0 HKL_base'));
  recs.push(pad('CRYSTAL       0 HKL_base'));
  recs.push(pad('DATASET       0 HKL_base'));
  recs.push(pad('DCELL         0 ' + cell.map((v) => v.toFixed(4).padStart(10)).join('')));
  recs.push(pad('DWAVEL        0    0.00000'));
  // dataset 1 carries the input's wavelength when known; otherwise it is the placeholder 'echo' at 1.0 Å
  const ds1 = wavelength > 0 ? 'sextant' : 'echo';
  recs.push(pad('PROJECT       1 ' + ds1));
  recs.push(pad('CRYSTAL       1 ' + ds1));
  recs.push(pad('DATASET       1 ' + ds1));
  recs.push(pad('DCELL         1 ' + cell.map((v) => v.toFixed(4).padStart(10)).join('')));
  recs.push(pad('DWAVEL        1 ' + (wavelength > 0 ? wavelength : 1).toFixed(5).padStart(10)));
  recs.push(pad('END'));
  recs.push(pad('MTZENDOFHEADERS'));
  const dataBytes = ncol * nref * 4;
  const total = 80 + dataBytes + recs.length * 80;
  const buf = new ArrayBuffer(total);
  const dv = new DataView(buf), u8 = new Uint8Array(buf);
  'MTZ '.split('').forEach((ch, i) => (u8[i] = ch.charCodeAt(0)));
  dv.setInt32(4, (80 + dataBytes) / 4 + 1, true);
  u8[8] = 0x44; u8[9] = 0x41;
  let o = 80;
  for (let r = 0; r < nref; r++) for (let c = 0; c < ncol; c++) { dv.setFloat32(o, columns[c].data[r], true); o += 4; }
  for (const rec of recs) { for (let i = 0; i < 80; i++) u8[o + i] = rec.charCodeAt(i) & 0xff; o += 80; }
  return buf;
}

// ------------------------------------------------------------------ coordenadas (PDB / mmCIF)
const ELEMENT_Z = { H: 1, D: 1, C: 6, N: 7, O: 8, F: 9, NA: 11, MG: 12, P: 15, S: 16, CL: 17, K: 19, CA: 20, MN: 25, FE: 26, CO: 27, NI: 28, CU: 29, ZN: 30, SE: 34, BR: 35, I: 53 };
function guessElement(name, el) {
  if (el && el.trim()) return el.trim().toUpperCase();
  const n = name.trim().replace(/[0-9]/g, '');
  return (n[0] || 'C').toUpperCase();
}
function parseCompnd(text) { // COMPND MOL_ID/MOLECULE/CHAIN -> nome por cadeia
  const names = {};
  for (const block of text.split(/MOL_ID:/).slice(1)) {
    const mol = /MOLECULE:\s*([^;]*)/.exec(block), ch = /CHAIN:\s*([^;]*)/.exec(block);
    if (mol && ch) for (const c of ch[1].split(',').map((x) => x.trim()).filter(Boolean)) names[c] = mol[1].replace(/\s+/g, ' ').trim();
  }
  return names;
}
function parsePDB(text) {
  const atoms = []; let cryst = null; let compnd = '';
  for (const line of text.split(/\r?\n/)) {
    const rec = line.slice(0, 6);
    if (rec === 'COMPND') compnd += ' ' + line.slice(10).trimEnd();
    if (rec === 'CRYST1') cryst = { cell: [6, 15, 24, 33, 40, 47].map((s, i) => Number(line.slice(s, s + (i < 3 ? 9 : 7)))), spg: line.slice(55, 66).trim() };
    if (rec === 'ENDMDL') break;
    if (rec !== 'ATOM  ' && rec !== 'HETATM') continue;
    const name = line.slice(12, 16);
    atoms.push({
      het: rec === 'HETATM', serial: Number(line.slice(6, 11)), name: name.trim(), rawName: name,
      altLoc: line[16] || ' ', resName: line.slice(17, 20).trim(), chain: line[21] || 'A',
      resSeq: Number(line.slice(22, 26)), iCode: line[26] || ' ',
      x: Number(line.slice(30, 38)), y: Number(line.slice(38, 46)), z: Number(line.slice(46, 54)),
      occ: Number(line.slice(54, 60)) || 1, b: Number(line.slice(60, 66)) || 0,
      element: guessElement(name, line.slice(76, 78)),
    });
  }
  return { atoms, cryst, chainNames: parseCompnd(compnd) };
}
function cifTokens(line) {
  const out = []; let i = 0;
  while (i < line.length) {
    while (i < line.length && /\s/.test(line[i])) i++;
    if (i >= line.length) break;
    const q = line[i];
    if (q === "'" || q === '"') {
      let j = i + 1;
      while (j < line.length && !(line[j] === q && (j + 1 >= line.length || /\s/.test(line[j + 1])))) j++;
      out.push(line.slice(i + 1, j)); i = j + 1;
    } else { let j = i; while (j < line.length && !/\s/.test(line[j])) j++; out.push(line.slice(i, j)); i = j; }
  }
  return out;
}
function parseCIF(text) {
  const lines = text.split(/\r?\n/);
  const atoms = []; let cell = {};
  const entityDesc = {}; const chainEntity = {};
  for (let i = 0; i < lines.length; i++) {
    const l = lines[i].trim();
    // _entity (loop ou par chave-valor) -> descrição de cada entidade
    if (l === 'loop_' && i + 1 < lines.length && lines[i + 1].trim().startsWith('_entity.')) {
      const keys = []; let j = i + 1;
      while (j < lines.length && lines[j].trim().startsWith('_entity.')) { keys.push(lines[j].trim().slice(8).split(/\s/)[0]); j++; }
      const iId = keys.indexOf('id'), iD = keys.indexOf('pdbx_description');
      let buf = [];
      for (; j < lines.length; j++) {
        const t = lines[j].trim();
        if (!t || t === '#' || t.startsWith('loop_') || t.startsWith('_')) break;
        if (t.startsWith(';')) { buf.push(t.slice(1).trim() || ''); continue; }
        buf = buf.concat(cifTokens(t));
        while (buf.length >= keys.length) { const f = buf.splice(0, keys.length); if (iId >= 0 && iD >= 0) entityDesc[f[iId]] = f[iD]; }
      }
      i = j - 1; continue;
    }
    const em = l.match(/^_entity\.(id|pdbx_description)\s+(.+)$/);
    if (em) { const v = cifTokens(em[2])[0]; if (em[1] === 'id') entityDesc.__single = v; else entityDesc.__desc = v; }
    const cm = l.match(/^_cell\.(length_a|length_b|length_c|angle_alpha|angle_beta|angle_gamma)\s+(\S+)/);
    if (cm) cell[cm[1]] = Number(cm[2]);
    if (l === 'loop_' && i + 1 < lines.length && lines[i + 1].trim().startsWith('_atom_site.')) {
      const keys = []; let j = i + 1;
      while (j < lines.length && lines[j].trim().startsWith('_atom_site.')) { keys.push(lines[j].trim().slice(11).split(/\s/)[0]); j++; }
      const k = (n) => keys.indexOf(n);
      const iG = k('group_PDB'), iX = k('Cartn_x'), iY = k('Cartn_y'), iZ = k('Cartn_z'), iE = k('type_symbol'),
        iN = k('auth_atom_id') >= 0 ? k('auth_atom_id') : k('label_atom_id'),
        iR = k('auth_comp_id') >= 0 ? k('auth_comp_id') : k('label_comp_id'),
        iC = k('auth_asym_id') >= 0 ? k('auth_asym_id') : k('label_asym_id'),
        iS = k('auth_seq_id') >= 0 ? k('auth_seq_id') : k('label_seq_id'),
        iA = k('label_alt_id'), iO = k('occupancy'), iB = k('B_iso_or_equiv'), iM = k('pdbx_PDB_model_num'), iEnt = k('label_entity_id');
      let firstModel = null;
      for (; j < lines.length; j++) {
        const t = lines[j].trim();
        if (!t || t === '#' || t.startsWith('loop_') || t.startsWith('_')) break;
        const f = cifTokens(t);
        if (f.length < keys.length) continue;
        if (iM >= 0) { if (firstModel === null) firstModel = f[iM]; else if (f[iM] !== firstModel) continue; }
        const name = f[iN];
        if (iEnt >= 0 && !((f[iC] || 'A') in chainEntity) && f[iG] === 'ATOM') chainEntity[f[iC] || 'A'] = f[iEnt];
        atoms.push({
          het: f[iG] === 'HETATM', serial: atoms.length + 1, name, rawName: null,
          altLoc: iA >= 0 && f[iA] !== '.' && f[iA] !== '?' ? f[iA] : ' ', resName: f[iR], chain: (f[iC] || 'A'),
          resSeq: Number(f[iS]) || 0, iCode: ' ', x: Number(f[iX]), y: Number(f[iY]), z: Number(f[iZ]),
          occ: iO >= 0 ? Number(f[iO]) || 1 : 1, b: iB >= 0 ? Number(f[iB]) || 0 : 0,
          element: guessElement(name, iE >= 0 ? f[iE] : ''),
        });
      }
      i = j - 1;
    }
  }
  const cr = cell.length_a ? { cell: [cell.length_a, cell.length_b, cell.length_c, cell.angle_alpha, cell.angle_beta, cell.angle_gamma], spg: '' } : null;
  if (entityDesc.__single != null) entityDesc[entityDesc.__single] = entityDesc.__desc;
  const chainNames = {};
  for (const c in chainEntity) if (entityDesc[chainEntity[c]] && entityDesc[chainEntity[c]] !== '?') chainNames[c] = entityDesc[chainEntity[c]];
  return { atoms, cryst: cr, chainNames };
}
function parseCoordinates(text) {
  if (/^\s*data_/m.test(text) && /_atom_site\./.test(text)) return parseCIF(text);
  return parsePDB(text);
}

const BACKBONE = new Set(['N', 'CA', 'C', 'O', 'CB', 'OXT']);
const WATER = new Set(['HOH', 'WAT', 'DOD', 'H2O']);

function chainSummary(parsed) {
  const map = new Map();
  for (const a of parsed.atoms) {
    if (!map.has(a.chain)) map.set(a.chain, { id: a.chain, name: (parsed.chainNames || {})[a.chain] || '', res: new Set(), atoms: 0, ligands: new Set(), waters: 0 });
    const c = map.get(a.chain);
    if (WATER.has(a.resName)) { c.waters++; continue; }
    if (a.element === 'H' || a.element === 'D') continue;
    const key = a.resSeq + '|' + a.iCode;
    if (a.het && a.resName !== 'MSE') { c.ligands.add(key + a.resName); continue; }
    c.res.add(key); c.atoms++;
  }
  return Array.from(map.values()).map((c) => ({ id: c.id, name: c.name, nres: c.res.size, natoms: c.atoms, nlig: c.ligands.size, waters: c.waters, polymer: c.res.size > 0 }));
}
function modelChains(model) { const out = []; for (const a of model.atoms) if (!out.includes(a.chain)) out.push(a.chain); return out; }
function chainMapping(model, nCopies) {
  // PDB has one character for the chain. Copy 1 keeps the original single-character IDs; everything else gets
  // a free character. If they run out (>62 chains), letters are reused with residue numbers offset by 1000
  // so every atom label stays unique.
  const orig = modelChains(model);
  const alphabet = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'.split('');
  const taken = new Set(orig.filter((c) => c.length === 1));
  const pool = alphabet.filter((c) => !taken.has(c));
  let wrap = 0, cycle = 0;
  const next = () => {
    if (pool.length) return { id: pool.shift(), off: 0 };
    const id = alphabet[cycle % alphabet.length]; if (cycle % alphabet.length === alphabet.length - 1) wrap++; cycle++;
    return { id, off: 1000 * (wrap + 1) };
  };
  const maps = [], offsets = [];
  const firstUse = new Set();
  for (let k = 0; k < nCopies; k++) {
    const m = {}, o = {};
    for (const c of orig) {
      let v;
      if (k === 0 && c.length === 1 && !firstUse.has(c)) { v = { id: c, off: 0 }; firstUse.add(c); }
      else v = next();
      m[c] = v.id; o[c] = v.off;
    }
    maps.push(m); offsets.push(o);
  }
  maps.offsets = offsets;
  maps.overflow = wrap > 0 || cycle > 0;
  return maps;
}
function prepareModel(parsed, opts = {}) {
  const src = parsed.atoms;
  // pLDDT por resíduo (quando o modelo é AlphaFold, o B-factor guarda o pLDDT)
  const resKey = (a) => a.chain + '|' + a.resSeq + '|' + a.iCode;
  const resB = new Map();
  for (const a of src) if (a.name === 'CA') resB.set(resKey(a), a.b);
  const kept = [];
  const chainSet = opts.chains && opts.chains.length ? new Set(opts.chains) : null;
  for (const a of src) {
    if (chainSet && !chainSet.has(a.chain)) continue;
    if (WATER.has(a.resName)) continue;
    if (a.element === 'H' || a.element === 'D') continue;
    if (!(a.altLoc === ' ' || a.altLoc === 'A' || a.altLoc === '1' || a.altLoc === '')) continue;
    if (a.het && !opts.keepHetero && a.resName !== 'MSE') continue;
    if (opts.polyAla && !BACKBONE.has(a.name)) continue;
    if (opts.plddtCut != null && opts.plddtCut > 0) {
      const b = resB.has(resKey(a)) ? resB.get(resKey(a)) : a.b;
      if (b < opts.plddtCut) continue;
    }
    if (![a.x, a.y, a.z].every(isFinite)) continue;
    kept.push(a);
  }
  if (kept.length < 10) throw new Error(chainSet ? 'Fewer than 10 protein atoms in the selected chains.' : 'Fewer than 10 atoms left in the model after filtering.');
  let cx = 0, cy = 0, cz = 0;
  for (const a of kept) { cx += a.x; cy += a.y; cz += a.z; }
  const n = kept.length; cx /= n; cy /= n; cz /= n;
  const xyzw = new Float32Array(n * 4);
  let sz2 = 0;
  for (const a of kept) { const z = ELEMENT_Z[a.element] || 6; sz2 += z * z; }
  const norm = 1 / Math.sqrt(sz2);
  let rmax = 0, r2sum = 0;
  const residues = new Set();
  const ca = [];
  kept.forEach((a, i) => {
    const x = a.x - cx, y = a.y - cy, z = a.z - cz;
    xyzw[i * 4] = x; xyzw[i * 4 + 1] = y; xyzw[i * 4 + 2] = z;
    xyzw[i * 4 + 3] = (ELEMENT_Z[a.element] || 6) * norm;
    const r2 = x * x + y * y + z * z; rmax = Math.max(rmax, r2); r2sum += r2;
    residues.add(resKey(a));
    if (a.name === 'CA') ca.push(x, y, z);
  });
  if (ca.length < 9) for (let i = 0; i < n; i += 8) ca.push(xyzw[i * 4], xyzw[i * 4 + 1], xyzw[i * 4 + 2]);
  return {
    atoms: kept, center: [cx, cy, cz], xyzw, natoms: n, radius: Math.sqrt(rmax), rmsRadius: Math.sqrt(r2sum / n),
    nres: residues.size, ca: new Float32Array(ca), mass: residues.size * 110,
  };
}

function poseCartesian(model, pose, cell) {
  // posição cartesiana de cada átomo: R·(x - c) + O·t
  const R = quatToMat(pose.q), T = M3.vec(cell.O, pose.t);
  return (x, y, z) => { const v = M3.vec(R, [x, y, z]); return [v[0] + T[0], v[1] + T[1], v[2] + T[2]]; };
}


// ------------------------------------------------------------------ mmCIF from a PDB text (placed model)
function pdbToMmcif(pdbText, name) {
  const q = (v) => { v = String(v == null ? '' : v).trim(); if (!v) return '.'; return /[\s'"]/.test(v) || /^[_#$;\[\]]/.test(v) ? `'${v.replace(/'/g, '')}'` : v; };
  const L = ['data_' + String(name || 'model').replace(/[^A-Za-z0-9_.-]/g, '_'), '#'];
  const cry = pdbText.split(/\r?\n/).find((l) => l.startsWith('CRYST1'));
  if (cry) {
    const c = [cry.slice(6, 15), cry.slice(15, 24), cry.slice(24, 33), cry.slice(33, 40), cry.slice(40, 47), cry.slice(47, 54)].map(Number);
    ['length_a', 'length_b', 'length_c', 'angle_alpha', 'angle_beta', 'angle_gamma'].forEach((k, i) => L.push(`_cell.${k} ${c[i]}`));
    L.push(`_symmetry.space_group_name_H-M ${q(cry.slice(55, 66))}`, '#');
  }
  const rem = pdbText.split(/\r?\n/).filter((l) => /^REMARK\s+\S/.test(l)).map((l) => l.slice(6).trim().replace(/^\d+\s*/, '')).filter(Boolean);
  if (rem.length) L.push('_struct.title ' + q(rem[0].slice(0, 200)), '#');
  L.push('loop_', ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id', 'label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy', 'B_iso_or_equiv', 'auth_seq_id', 'auth_comp_id', 'auth_asym_id', 'auth_atom_id', 'pdbx_PDB_model_num'].map((k) => '_atom_site.' + k));
  let n = 0;
  for (const l of pdbText.split(/\r?\n/)) {
    if (!/^(ATOM  |HETATM)/.test(l)) continue;
    n++;
    const atom = l.slice(12, 16).trim(), res = l.slice(17, 20).trim(), ch = l.slice(21, 22).trim() || 'A', seq = l.slice(22, 26).trim(), ins = l.slice(26, 27).trim();
    const el = (l.slice(76, 78).trim() || atom.replace(/[^A-Za-z]/g, '').slice(0, 1)).toUpperCase();
    L.push([l.slice(0, 6).trim(), n, el, q(atom), q(l.slice(16, 17)), res, ch, 1, seq, q(ins), Number(l.slice(30, 38)).toFixed(3), Number(l.slice(38, 46)).toFixed(3), Number(l.slice(46, 54)).toFixed(3), (Number(l.slice(54, 60)) || 1).toFixed(2), (Number(l.slice(60, 66)) || 0).toFixed(2), seq, res, ch, q(atom), 1].join(' '));
  }
  L.push('#');
  return L.join('\n') + '\n';
}

function writePDB(model, poses, cell, spgName, remarks = []) {
  const lines = [];
  for (const r of remarks) lines.push(('REMARK   1 ' + r).slice(0, 80));
  const p = cell.params;
  lines.push('CRYST1' + p[0].toFixed(3).padStart(9) + p[1].toFixed(3).padStart(9) + p[2].toFixed(3).padStart(9) +
    p[3].toFixed(2).padStart(7) + p[4].toFixed(2).padStart(7) + p[5].toFixed(2).padStart(7) + ' ' + (spgName || 'P 1').padEnd(11) + '   1');
  for (let i = 0; i < 3; i++)
    lines.push(`SCALE${i + 1}    ` + [0, 1, 2].map((j) => (Math.abs(cell.M[i * 3 + j]) < 5e-7 ? 0 : cell.M[i * 3 + j]).toFixed(6).padStart(10)).join('') + '     0.00000');
  const maps = chainMapping(model, poses.length);
  let serial = 1;
  poses.forEach((pose, ci) => {
    const f = poseCartesian(model, pose, cell);
    let prevCh = null;
    model.atoms.forEach((a, i) => {
      const ch = maps[ci][a.chain] || 'A';
      const resOut = a.resSeq + (maps.offsets[ci][a.chain] || 0);
      if (prevCh !== null && ch !== prevCh) lines.push('TER');
      prevCh = ch;
      const [x, y, z] = f(model.xyzw[i * 4], model.xyzw[i * 4 + 1], model.xyzw[i * 4 + 2]);
      const name = a.rawName && a.rawName.length === 4 ? a.rawName : (a.element.length === 1 && a.name.length < 4 ? ' ' + a.name : a.name).padEnd(4);
      lines.push((a.het ? 'HETATM' : 'ATOM  ') + String(serial++ % 100000).padStart(5) + ' ' + name.slice(0, 4) + ' ' +
        a.resName.padStart(3).slice(0, 3) + ' ' + ch + String(resOut).padStart(4) + (a.iCode || ' ') + '   ' +
        x.toFixed(3).padStart(8) + y.toFixed(3).padStart(8) + z.toFixed(3).padStart(8) +
        (a.occ || 1).toFixed(2).padStart(6) + (a.b || 0).toFixed(2).padStart(6) + '          ' + a.element.padStart(2));
    });
    lines.push('TER');
  });
  lines.push('END');
  return lines.join('\n') + '\n';
}

// ------------------------------------------------------------------ preparação das reflexões
function chothiaLeskRms(identity) { // identity em fração (0–1)
  const H = 1 - Math.max(0, Math.min(1, identity));
  // floor of 0.8 Å: even a model with the same sequence differs from the crystal by coordinate error,
  // loop and domain movements; 0.4 Å would give full weight to high-resolution terms the model cannot fit
  return Math.max(0.8, 0.40 * Math.exp(1.87 * H));
}

function prepareReflections(data, opts) {
  const { cell } = data;
  const sym = symmetryInfo(data.ops, cell);
  const MT = M3.T(cell.M);
  const dlow = opts.dlow || 1e9, dhigh = opts.dhigh || 0;
  const s2min = 1 / (dlow * dlow), s2max = 1 / (dhigh * dhigh);
  const rms = opts.rms != null ? opts.rms : 1.5;
  const nOps = sym.nOps, nU = sym.uniq.length;
  const keep = [];
  for (let r = 0; r < data.n; r++) {
    const h = [data.hkl[r * 3], data.hkl[r * 3 + 1], data.hkl[r * 3 + 2]];
    if (h[0] === 0 && h[1] === 0 && h[2] === 0) continue;
    const q = M3.vec(MT, h);
    const s2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
    if (s2 < s2min || s2 > s2max) continue;
    const I = data.I[r];
    if (!isFinite(I)) continue;
    let eps = 0, absent = false;
    for (const op of sym.ops) {
      const S = op.R;
      const sh = [S[0] * h[0] + S[3] * h[1] + S[6] * h[2], S[1] * h[0] + S[4] * h[1] + S[7] * h[2], S[2] * h[0] + S[5] * h[1] + S[8] * h[2]];
      if (Math.abs(sh[0] - h[0]) < 1e-6 && Math.abs(sh[1] - h[1]) < 1e-6 && Math.abs(sh[2] - h[2]) < 1e-6) {
        eps++;
        const b = h[0] * op.t[0] + h[1] * op.t[1] + h[2] * op.t[2];
        if (Math.abs(b - Math.round(b)) > 1e-3) absent = true;
      }
    }
    if (absent) continue;
    keep.push({ r, h, s2, I: Math.max(I, 0), eps });
  }
  if (keep.length < 50) throw new Error(`Only ${keep.length} reflections in the resolution range; widen it.`);
  // subamostragem uniforme (para o modo CPU)
  let sel = keep;
  if (opts.maxRefl && keep.length > opts.maxRefl) {
    const sorted = keep.slice().sort((a, b) => a.s2 - b.s2);
    const step = sorted.length / opts.maxRefl;
    sel = [];
    for (let i = 0; i < opts.maxRefl; i++) sel.push(sorted[Math.floor(i * step)]);
  }
  // normalização em E² por bins de resolução (com interpolação linear entre centros)
  const sorted = keep.slice().sort((a, b) => a.s2 - b.s2);
  const nb = Math.max(4, Math.min(30, Math.floor(sorted.length / 150)));
  const centers = [], means = [];
  for (let b = 0; b < nb; b++) {
    const i0 = Math.floor(b * sorted.length / nb), i1 = Math.floor((b + 1) * sorted.length / nb);
    let si = 0, ss = 0;
    for (let i = i0; i < i1; i++) { si += sorted[i].I / sorted[i].eps; ss += sorted[i].s2; }
    centers.push(ss / (i1 - i0)); means.push(Math.max(si / (i1 - i0), 1e-12));
  }
  const meanAt = (s2) => {
    if (s2 <= centers[0]) return means[0];
    if (s2 >= centers[nb - 1]) return means[nb - 1];
    let b = 0; while (centers[b + 1] < s2) b++;
    const f = (s2 - centers[b]) / (centers[b + 1] - centers[b]);
    return Math.exp(Math.log(means[b]) * (1 - f) + Math.log(means[b + 1]) * f);
  };
  const nr = sel.length;
  const rd = new Float32Array(nr * 4);
  const pRF = new Float32Array(nr * nU * 4), pAll = new Float32Array(nr * nOps * 4), aAll = new Float32Array(nr * nOps * 4);
  const hkl = new Int32Array(nr * 3);
  let sw = 0, swy = 0, swyy = 0;
  const dfac = (2 * Math.PI * Math.PI / 3) * rms * rms;
  sel.forEach((e, r) => {
    const { h } = e;
    hkl.set(h, r * 3);
    const y = Math.min(e.I / (e.eps * meanAt(e.s2)), 10);
    const w = Math.exp(-2 * dfac * e.s2);
    rd[r * 4] = y; rd[r * 4 + 1] = w; rd[r * 4 + 2] = 1 / e.eps; rd[r * 4 + 3] = e.s2;
    sw += w; swy += w * y; swyy += w * y * y;
    sym.uniq.forEach((op, k) => {
      const S = op.R;
      const sh = [S[0] * h[0] + S[3] * h[1] + S[6] * h[2], S[1] * h[0] + S[4] * h[1] + S[7] * h[2], S[2] * h[0] + S[5] * h[1] + S[8] * h[2]];
      const p = M3.vec(MT, sh);
      pRF.set([p[0], p[1], p[2], 0], (r * nU + k) * 4);
    });
    sym.ops.forEach((op, k) => {
      const S = op.R;
      const sh = [S[0] * h[0] + S[3] * h[1] + S[6] * h[2], S[1] * h[0] + S[4] * h[1] + S[7] * h[2], S[2] * h[0] + S[5] * h[1] + S[8] * h[2]];
      const p = M3.vec(MT, sh);
      const b = h[0] * op.t[0] + h[1] * op.t[1] + h[2] * op.t[2];
      pAll.set([p[0], p[1], p[2], b - Math.floor(b)], (r * nOps + k) * 4);
      aAll.set([sh[0], sh[1], sh[2], 0], (r * nOps + k) * 4);
    });
  });
  const dmaxAct = 1 / Math.sqrt(sorted[0].s2), dminAct = 1 / Math.sqrt(sorted[sorted.length - 1].s2);
  return {
    nr, nU, nOps, rd, pRF, pAll, aAll, hkl, sw, swy, swyy, sym, rms,
    resRange: [dmaxAct, dminAct], nTotal: keep.length,
  };
}

function ccFromSums(sw, sx, sxx, sxy, swy, swyy) {
  const num = sw * sxy - sx * swy;
  const den = (sw * sxx - sx * sx) * (sw * swyy - swy * swy);
  return den > 0 ? num / Math.sqrt(den) : 0;
}
function ccOfF(F, refl) {
  let sx = 0, sxx = 0, sxy = 0;
  for (let r = 0; r < refl.nr; r++) {
    const x = (F[2 * r] * F[2 * r] + F[2 * r + 1] * F[2 * r + 1]) * refl.rd[r * 4 + 2];
    const w = refl.rd[r * 4 + 1];
    sx += w * x; sxx += w * x * x; sxy += w * x * refl.rd[r * 4];
  }
  return ccFromSums(refl.sw, sx, sxx, sxy, refl.swy, refl.swyy);
}

// ------------------------------------------------------------------ amostragem de rotações
function superFibonacciRotations(n) {
  const phi = Math.SQRT2, psi = 1.533751168755204288118041;
  const out = []; const N = 2 * n;
  for (let i = 0; i < N; i++) {
    const s = i + 0.5, r = Math.sqrt(s / N), R = Math.sqrt(1 - s / N);
    const a = TAU * s / phi, b = TAU * s / psi;
    const w = R * Math.cos(b);
    if (w < 0) continue;
    out.push([w, r * Math.sin(a), r * Math.cos(a), R * Math.sin(b)]);
  }
  return out;
}
function rotationsForStep(stepDeg) {
  const d = stepDeg * D2R;
  return superFibonacciRotations(Math.ceil(8 * Math.PI * Math.PI / (d * d * d)));
}
function packQuats(list) {
  const f = new Float32Array(list.length * 4);
  list.forEach((q, i) => { f[i * 4] = q[1]; f[i * 4 + 1] = q[2]; f[i * 4 + 2] = q[3]; f[i * 4 + 3] = q[0]; });
  return f;
}
function packPoses(list) {
  const f = new Float32Array(list.length * 8);
  list.forEach((p, i) => {
    f.set([p.q[1], p.q[2], p.q[3], p.q[0], p.t[0], p.t[1], p.t[2], 0], i * 8);
  });
  return f;
}

function gridSpec(model, dhigh, maxN) {
  const D = 2 * model.radius;
  const qmax = 1 / dhigh;
  let over = 3, n;
  for (;;) {
    const dq = 1 / (over * D);
    n = 2 * Math.ceil(qmax / dq + 2) + 1;
    if (n <= maxN || over <= 2) return { n, dq, c: (n - 1) / 2, qmax: qmax + 1.5 * dq, oversample: over };
    over -= 0.25;
  }
}

// ------------------------------------------------------------------ backend CPU
const CPUBackend = {
  name: 'CPU',
  async intensityGrid(model, spec, progress) {
    const { n, dq, c, qmax } = spec;
    const N3 = n * n * n;
    const re = new Float64Array(N3), im = new Float64Array(N3);
    const ex = new Float64Array(2 * n), ey = new Float64Array(2 * n), ez = new Float64Array(2 * n);
    const rad = qmax / dq, rad2 = rad * rad;
    const na = model.natoms, A = model.xyzw;
    for (let a = 0; a < na; a++) {
      const x = A[a * 4], y = A[a * 4 + 1], z = A[a * 4 + 2], w = A[a * 4 + 3];
      for (let i = 0; i < n; i++) {
        const q = (i - c) * dq;
        ex[2 * i] = Math.cos(TAU * q * x) * w; ex[2 * i + 1] = Math.sin(TAU * q * x) * w;
        ey[2 * i] = Math.cos(TAU * q * y); ey[2 * i + 1] = Math.sin(TAU * q * y);
        ez[2 * i] = Math.cos(TAU * q * z); ez[2 * i + 1] = Math.sin(TAU * q * z);
      }
      for (let i = 0; i < n; i++) {
        const di = i - c;
        if (di * di > rad2) continue;
        for (let j = 0; j < n; j++) {
          const dj = j - c;
          const rem = rad2 - di * di - dj * dj;
          if (rem < 0) continue;
          const kmax = Math.min(n - 1, Math.floor(c + Math.sqrt(rem)));
          const axr = ex[2 * i] * ey[2 * j] - ex[2 * i + 1] * ey[2 * j + 1];
          const axi = ex[2 * i] * ey[2 * j + 1] + ex[2 * i + 1] * ey[2 * j];
          let idx = (i * n + j) * n + c;
          for (let k = c; k <= kmax; k++, idx++) {
            re[idx] += axr * ez[2 * k] - axi * ez[2 * k + 1];
            im[idx] += axr * ez[2 * k + 1] + axi * ez[2 * k];
          }
        }
      }
      if (progress && (a & 255) === 0) await progress(a / na);
    }
    const g = new Float32Array(N3);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) for (let k = c; k < n; k++) {
      const idx = (i * n + j) * n + k;
      const v = re[idx] * re[idx] + im[idx] * im[idx];
      g[idx] = v;
      g[((n - 1 - i) * n + (n - 1 - j)) * n + (n - 1 - k)] = v;
    }
    return { data: g, n, dq, c };
  },

  async rotationScores(grid, refl, quats, progress) {
    const nq = quats.length / 4, out = new Float32Array(nq);
    const { n, c } = grid, inv = 1 / grid.dq, g = grid.data, nn = n * n;
    const { nr, nU, pRF, rd } = refl;
    for (let qi = 0; qi < nq; qi++) {
      const R = quatToMat([quats[qi * 4 + 3], quats[qi * 4], quats[qi * 4 + 1], quats[qi * 4 + 2]]);
      let sx = 0, sxx = 0, sxy = 0;
      for (let r = 0; r < nr; r++) {
        let x = 0;
        for (let k = 0; k < nU; k++) {
          const o = (r * nU + k) * 4, px = pRF[o], py = pRF[o + 1], pz = pRF[o + 2];
          // q = Rᵀ p
          const gx = (R[0] * px + R[3] * py + R[6] * pz) * inv + c;
          const gy = (R[1] * px + R[4] * py + R[7] * pz) * inv + c;
          const gz = (R[2] * px + R[5] * py + R[8] * pz) * inv + c;
          const i0 = Math.floor(gx), j0 = Math.floor(gy), k0 = Math.floor(gz);
          if (i0 < 0 || j0 < 0 || k0 < 0 || i0 >= n - 1 || j0 >= n - 1 || k0 >= n - 1) continue;
          const dx = gx - i0, dy = gy - j0, dz = gz - k0;
          const b = (i0 * n + j0) * n + k0;
          const c00 = g[b] + (g[b + nn] - g[b]) * dx;
          const c01 = g[b + 1] + (g[b + nn + 1] - g[b + 1]) * dx;
          const c10 = g[b + n] + (g[b + nn + n] - g[b + n]) * dx;
          const c11 = g[b + n + 1] + (g[b + nn + n + 1] - g[b + n + 1]) * dx;
          const c0 = c00 + (c10 - c00) * dy, c1 = c01 + (c11 - c01) * dy;
          x += c0 + (c1 - c0) * dz;
        }
        x *= rd[r * 4 + 2];
        const w = rd[r * 4 + 1];
        sx += w * x; sxx += w * x * x; sxy += w * x * rd[r * 4];
      }
      out[qi] = ccFromSums(refl.sw, sx, sxx, sxy, refl.swy, refl.swyy);
      if (progress && (qi & 127) === 0) await progress(qi / nq);
    }
    return out;
  },

  async modelSF(model, refl, q) {
    const R = quatToMat(q);
    const { nr, nOps, pAll } = refl;
    const out = new Float32Array(nr * nOps * 2);
    const A = model.xyzw, na = model.natoms;
    for (let i = 0; i < nr * nOps; i++) {
      const px = pAll[i * 4], py = pAll[i * 4 + 1], pz = pAll[i * 4 + 2], b = pAll[i * 4 + 3];
      const qx = R[0] * px + R[3] * py + R[6] * pz, qy = R[1] * px + R[4] * py + R[7] * pz, qz = R[2] * px + R[5] * py + R[8] * pz;
      let re = 0, im = 0;
      for (let a = 0; a < na; a++) {
        const ph = TAU * (qx * A[a * 4] + qy * A[a * 4 + 1] + qz * A[a * 4 + 2]);
        re += A[a * 4 + 3] * Math.cos(ph); im += A[a * 4 + 3] * Math.sin(ph);
      }
      const cb = Math.cos(TAU * b), sb = Math.sin(TAU * b);
      out[2 * i] = re * cb - im * sb; out[2 * i + 1] = re * sb + im * cb;
    }
    return out;
  },

  async translationScores(refl, c, ff, box, progress) {
    const [nx, ny, nz] = box.count, [Nx, Ny, Nz] = box.full;
    const { nr, nOps, aAll, rd } = refl;
    const nrk = nr * nOps;
    const tab = (m) => { const t = new Float64Array(2 * m); for (let i = 0; i < m; i++) { t[2 * i] = Math.cos(TAU * i / m); t[2 * i + 1] = Math.sin(TAU * i / m); } return t; };
    const TX = tab(Nx), TY = tab(Ny), TZ = tab(Nz);
    const ia = new Int32Array(nrk), ib = new Int32Array(nrk), ic = new Int32Array(nrk);
    for (let i = 0; i < nrk; i++) { ia[i] = aAll[i * 4]; ib[i] = aAll[i * 4 + 1]; ic[i] = aAll[i * 4 + 2]; }
    const mod = (v, m) => ((v % m) + m) % m;
    const out = new Float32Array(nx * ny * nz);
    const cuv = new Float64Array(2 * nrk);
    for (let u = 0; u < nx; u++) {
      for (let v = 0; v < ny; v++) {
        for (let i = 0; i < nrk; i++) {
          const xi = 2 * mod(ia[i] * u, Nx), yi = 2 * mod(ib[i] * v, Ny);
          const er = TX[xi] * TY[yi] - TX[xi + 1] * TY[yi + 1], ei = TX[xi] * TY[yi + 1] + TX[xi + 1] * TY[yi];
          cuv[2 * i] = c[2 * i] * er - c[2 * i + 1] * ei; cuv[2 * i + 1] = c[2 * i] * ei + c[2 * i + 1] * er;
        }
        for (let w = 0; w < nz; w++) {
          let sx = 0, sxx = 0, sxy = 0;
          for (let r = 0; r < nr; r++) {
            let Fr = ff ? ff[2 * r] : 0, Fi = ff ? ff[2 * r + 1] : 0;
            for (let k = 0; k < nOps; k++) {
              const i = r * nOps + k, zi = 2 * mod(ic[i] * w, Nz);
              Fr += cuv[2 * i] * TZ[zi] - cuv[2 * i + 1] * TZ[zi + 1];
              Fi += cuv[2 * i] * TZ[zi + 1] + cuv[2 * i + 1] * TZ[zi];
            }
            const x = (Fr * Fr + Fi * Fi) * rd[r * 4 + 2], wt = rd[r * 4 + 1];
            sx += wt * x; sxx += wt * x * x; sxy += wt * x * rd[r * 4];
          }
          out[(u * ny + v) * nz + w] = ccFromSums(refl.sw, sx, sxx, sxy, refl.swy, refl.swyy);
        }
      }
      if (progress) await progress((u + 1) / nx);
    }
    return out;
  },

  async fcalc(hs, atoms, el, fe, nel, progress) {
    const nr = hs.length / 4, na = atoms.length / 4;
    const out = new Float32Array(nr * 2);
    for (let r = 0; r < nr; r++) {
      const h = hs[r * 4], k = hs[r * 4 + 1], l = hs[r * 4 + 2], s2 = hs[r * 4 + 3];
      let re = 0, im = 0;
      for (let a = 0; a < na; a++) {
        const f = fe[r * nel + el[a]] * Math.exp(-0.25 * atoms[a * 4 + 3] * s2);
        const ph = TAU * (h * atoms[a * 4] + k * atoms[a * 4 + 1] + l * atoms[a * 4 + 2]);
        re += f * Math.cos(ph); im += f * Math.sin(ph);
      }
      out[2 * r] = re; out[2 * r + 1] = im;
      if (progress && (r & 255) === 0) await progress(r / nr);
    }
    return out;
  },

  async poseScores(model, refl, poses, ff) {
    const out = new Float32Array(poses.length);
    const { nr, nOps, aAll } = refl;
    const cache = new Map();
    for (let pi = 0; pi < poses.length; pi++) {
      const key = poses[pi].q.join(',');
      if (!cache.has(key)) cache.set(key, await this.modelSF(model, refl, poses[pi].q));
      const c = cache.get(key);
      const t = poses[pi].t;
      const F = new Float64Array(2 * nr);
      for (let r = 0; r < nr; r++) {
        let Fr = ff ? ff[2 * r] : 0, Fi = ff ? ff[2 * r + 1] : 0;
        for (let k = 0; k < nOps; k++) {
          const i = r * nOps + k;
          const ph = TAU * (aAll[i * 4] * t[0] + aAll[i * 4 + 1] * t[1] + aAll[i * 4 + 2] * t[2]);
          const cs = Math.cos(ph), sn = Math.sin(ph);
          Fr += c[2 * i] * cs - c[2 * i + 1] * sn; Fi += c[2 * i] * sn + c[2 * i + 1] * cs;
        }
        F[2 * r] = Fr; F[2 * r + 1] = Fi;
      }
      out[pi] = ccOfF(F, refl);
    }
    return out;
  },
};

// ------------------------------------------------------------------ backend WebGPU
const WGSL_COMMON = /* wgsl */`
const TAU: f32 = 6.283185307179586;
fn invrot(q: vec4<f32>, v: vec3<f32>) -> vec3<f32> {
  let u = -q.xyz;
  let t = 2.0 * cross(u, v);
  return v + q.w * t + cross(u, t);
}
fn cmul(a: vec2<f32>, b: vec2<f32>) -> vec2<f32> { return vec2<f32>(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }
fn ccsum(t: vec4<f32>, sw: f32, swy: f32, swyy: f32) -> f32 {
  let num = sw * t.z - t.x * swy;
  let den = (sw * t.y - t.x * t.x) * (sw * swyy - swy * swy);
  if (den <= 0.0) { return 0.0; }
  return num / sqrt(den);
}
`;

const WGSL_GRID = WGSL_COMMON + /* wgsl */`
struct GP { off: u32, count: u32, n: u32, natoms: u32, dq: f32, c: f32, qmax2: f32, pad: f32 };
@group(0) @binding(0) var<uniform> P: GP;
@group(0) @binding(1) var<storage, read> atoms: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read_write> grid: array<f32>;
var<workgroup> tile: array<vec4<f32>, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let lid = (wid.x + wid.y * nwg.x) * 64u + li;
  let valid = lid < P.count;
  let idx = P.off + lid;
  let n = P.n;
  var q = vec3<f32>(0.0);
  if (valid) {
    let i = idx / (n * n); let j = (idx / n) % n; let k = idx % n;
    q = (vec3<f32>(f32(i), f32(j), f32(k)) - vec3<f32>(P.c)) * P.dq;
  }
  let inside = valid && dot(q, q) <= P.qmax2;
  var re = 0.0; var im = 0.0;
  let ntiles = (P.natoms + 63u) / 64u;
  for (var t = 0u; t < ntiles; t = t + 1u) {
    let ai = t * 64u + li;
    if (ai < P.natoms) { tile[li] = atoms[ai]; } else { tile[li] = vec4<f32>(0.0); }
    workgroupBarrier();
    if (inside) {
      for (var m = 0u; m < 64u; m = m + 1u) {
        let a = tile[m];
        let ph = TAU * fract(dot(q, a.xyz));
        re = re + a.w * cos(ph); im = im + a.w * sin(ph);
      }
    }
    workgroupBarrier();
  }
  if (valid) { grid[idx] = select(0.0, re * re + im * im, inside); }
}`;

const WGSL_ROT = WGSL_COMMON + /* wgsl */`
struct RP { off: u32, count: u32, n: u32, nrefl: u32, nk: u32, p0: u32, p1: u32, p2: u32,
            c: f32, invdq: f32, sw: f32, swy: f32, swyy: f32, p3: f32, p4: f32, p5: f32 };
@group(0) @binding(0) var<uniform> P: RP;
@group(0) @binding(1) var<storage, read> grid: array<f32>;
@group(0) @binding(2) var<storage, read> pv: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> rd: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> quats: array<vec4<f32>>;
@group(0) @binding(5) var<storage, read_write> outv: array<f32>;
var<workgroup> red: array<vec4<f32>, 64>;
fn gv(i: i32, j: i32, k: i32, n: i32) -> f32 { return grid[(i * n + j) * n + k]; }
fn interp(x: vec3<f32>) -> f32 {
  let n = i32(P.n);
  let f = floor(x);
  let i0 = vec3<i32>(f);
  if (i0.x < 0 || i0.y < 0 || i0.z < 0 || i0.x >= n - 1 || i0.y >= n - 1 || i0.z >= n - 1) { return 0.0; }
  let d = x - f;
  let c00 = mix(gv(i0.x, i0.y, i0.z, n), gv(i0.x + 1, i0.y, i0.z, n), d.x);
  let c01 = mix(gv(i0.x, i0.y, i0.z + 1, n), gv(i0.x + 1, i0.y, i0.z + 1, n), d.x);
  let c10 = mix(gv(i0.x, i0.y + 1, i0.z, n), gv(i0.x + 1, i0.y + 1, i0.z, n), d.x);
  let c11 = mix(gv(i0.x, i0.y + 1, i0.z + 1, n), gv(i0.x + 1, i0.y + 1, i0.z + 1, n), d.x);
  return mix(mix(c00, c10, d.y), mix(c01, c11, d.y), d.z);
}
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let wl = wid.x + wid.y * nwg.x;
  if (wl >= P.count) { return; }
  let rot = P.off + wl;
  let qv = quats[rot];
  var acc = vec4<f32>(0.0);
  for (var r = li; r < P.nrefl; r = r + 64u) {
    let d = rd[r];
    var x = 0.0;
    for (var k = 0u; k < P.nk; k = k + 1u) {
      let q = invrot(qv, pv[r * P.nk + k].xyz);
      x = x + interp(q * P.invdq + vec3<f32>(P.c));
    }
    x = x * d.z;
    acc = acc + vec4<f32>(d.y * x, d.y * x * x, d.y * x * d.x, 0.0);
  }
  red[li] = acc;
  workgroupBarrier();
  for (var s = 32u; s > 0u; s = s >> 1u) {
    if (li < s) { red[li] = red[li] + red[li + s]; }
    workgroupBarrier();
  }
  if (li == 0u) { outv[rot] = ccsum(red[0], P.sw, P.swy, P.swyy); }
}`;

const WGSL_SF = WGSL_COMMON + /* wgsl */`
struct SP { off: u32, count: u32, natoms: u32, pad: u32, q: vec4<f32> };
@group(0) @binding(0) var<uniform> P: SP;
@group(0) @binding(1) var<storage, read> atoms: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> pv: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read_write> outv: array<vec2<f32>>;
var<workgroup> tile: array<vec4<f32>, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let lid = (wid.x + wid.y * nwg.x) * 64u + li;
  let valid = lid < P.count;
  let idx = P.off + lid;
  var q = vec3<f32>(0.0);
  var b = 0.0;
  if (valid) { let p = pv[idx]; q = invrot(P.q, p.xyz); b = p.w; }
  var G = vec2<f32>(0.0);
  let ntiles = (P.natoms + 63u) / 64u;
  for (var t = 0u; t < ntiles; t = t + 1u) {
    let ai = t * 64u + li;
    if (ai < P.natoms) { tile[li] = atoms[ai]; } else { tile[li] = vec4<f32>(0.0); }
    workgroupBarrier();
    if (valid) {
      for (var m = 0u; m < 64u; m = m + 1u) {
        let a = tile[m];
        let ph = TAU * fract(dot(q, a.xyz));
        G = G + a.w * vec2<f32>(cos(ph), sin(ph));
      }
    }
    workgroupBarrier();
  }
  if (valid) {
    let ph = TAU * b;
    outv[idx] = cmul(G, vec2<f32>(cos(ph), sin(ph)));
  }
}`;

const WGSL_TF = WGSL_COMMON + /* wgsl */`
struct TP { off: u32, count: u32, nrefl: u32, nk: u32, nx: u32, ny: u32, nz: u32, fx: u32,
            fy: u32, fz: u32, pa: u32, pb: u32, sw: f32, swy: f32, swyy: f32, pad2: f32 };
@group(0) @binding(0) var<uniform> P: TP;
@group(0) @binding(1) var<storage, read> av: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> cv: array<vec2<f32>>;
@group(0) @binding(3) var<storage, read> ff: array<vec2<f32>>;
@group(0) @binding(4) var<storage, read> rd: array<vec4<f32>>;
@group(0) @binding(5) var<storage, read_write> outv: array<f32>;
var<workgroup> red: array<vec4<f32>, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let wl = wid.x + wid.y * nwg.x;
  if (wl >= P.count) { return; }
  let tid = P.off + wl;
  let u = tid / (P.ny * P.nz);
  let v = (tid / P.nz) % P.ny;
  let w = tid % P.nz;
  let t = vec3<f32>(f32(u) / f32(P.fx), f32(v) / f32(P.fy), f32(w) / f32(P.fz));
  var acc = vec4<f32>(0.0);
  for (var r = li; r < P.nrefl; r = r + 64u) {
    var F = ff[r];
    for (var k = 0u; k < P.nk; k = k + 1u) {
      let i = r * P.nk + k;
      let ph = TAU * fract(dot(av[i].xyz, t));
      F = F + cmul(cv[i], vec2<f32>(cos(ph), sin(ph)));
    }
    let d = rd[r];
    let x = dot(F, F) * d.z;
    acc = acc + vec4<f32>(d.y * x, d.y * x * x, d.y * x * d.x, 0.0);
  }
  red[li] = acc;
  workgroupBarrier();
  for (var s = 32u; s > 0u; s = s >> 1u) {
    if (li < s) { red[li] = red[li] + red[li + s]; }
    workgroupBarrier();
  }
  if (li == 0u) { outv[tid] = ccsum(red[0], P.sw, P.swy, P.swyy); }
}`;

const WGSL_POSE = WGSL_COMMON + /* wgsl */`
struct PP { off: u32, count: u32, nrefl: u32, nk: u32, natoms: u32, p0: u32, p1: u32, p2: u32,
            sw: f32, swy: f32, swyy: f32, p3: f32 };
@group(0) @binding(0) var<uniform> P: PP;
@group(0) @binding(1) var<storage, read> poses: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> pv: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> av: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> atoms: array<vec4<f32>>;
@group(0) @binding(5) var<storage, read> ff: array<vec2<f32>>;
@group(0) @binding(6) var<storage, read> rd: array<vec4<f32>>;
@group(0) @binding(7) var<storage, read_write> outv: array<f32>;
var<workgroup> tile: array<vec4<f32>, 64>;
var<workgroup> red: array<vec4<f32>, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let wl = wid.x + wid.y * nwg.x;
  if (wl >= P.count) { return; }
  let pid = P.off + wl;
  let qv = poses[2u * pid];
  let tv = poses[2u * pid + 1u].xyz;
  var acc = vec4<f32>(0.0);
  let nch = (P.nrefl + 63u) / 64u;
  let ntiles = (P.natoms + 63u) / 64u;
  for (var ch = 0u; ch < nch; ch = ch + 1u) {
    let r = ch * 64u + li;
    let vr = r < P.nrefl;
    var F = vec2<f32>(0.0);
    if (vr) { F = ff[r]; }
    for (var k = 0u; k < P.nk; k = k + 1u) {
      var q = vec3<f32>(0.0); var pw = 0.0; var a3 = vec3<f32>(0.0);
      if (vr) { let pp = pv[r * P.nk + k]; q = invrot(qv, pp.xyz); pw = pp.w; a3 = av[r * P.nk + k].xyz; }
      var G = vec2<f32>(0.0);
      for (var t = 0u; t < ntiles; t = t + 1u) {
        let ai = t * 64u + li;
        if (ai < P.natoms) { tile[li] = atoms[ai]; } else { tile[li] = vec4<f32>(0.0); }
        workgroupBarrier();
        if (vr) {
          for (var m = 0u; m < 64u; m = m + 1u) {
            let a = tile[m];
            let ph = TAU * fract(dot(q, a.xyz));
            G = G + a.w * vec2<f32>(cos(ph), sin(ph));
          }
        }
        workgroupBarrier();
      }
      if (vr) {
        let ph = TAU * fract(dot(a3, tv) + pw);
        F = F + cmul(G, vec2<f32>(cos(ph), sin(ph)));
      }
    }
    if (vr) {
      let d = rd[r];
      let x = dot(F, F) * d.z;
      acc = acc + vec4<f32>(d.y * x, d.y * x * x, d.y * x * d.x, 0.0);
    }
  }
  red[li] = acc;
  workgroupBarrier();
  for (var s = 32u; s > 0u; s = s >> 1u) {
    if (li < s) { red[li] = red[li] + red[li + s]; }
    workgroupBarrier();
  }
  if (li == 0u) { outv[pid] = ccsum(red[0], P.sw, P.swy, P.swyy); }
}`;

const WGSL_FC = WGSL_COMMON + /* wgsl */`
struct FP { off: u32, count: u32, natoms: u32, nel: u32 };
@group(0) @binding(0) var<uniform> P: FP;
@group(0) @binding(1) var<storage, read> hs: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> atoms: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> el: array<u32>;
@group(0) @binding(4) var<storage, read> fe: array<f32>;
@group(0) @binding(5) var<storage, read_write> outv: array<vec2<f32>>;
var<workgroup> tile: array<vec4<f32>, 64>;
var<workgroup> tel: array<u32, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let lid = (wid.x + wid.y * nwg.x) * 64u + li;
  let valid = lid < P.count;
  let idx = P.off + lid;
  var h = vec4<f32>(0.0);
  if (valid) { h = hs[idx]; }
  var G = vec2<f32>(0.0);
  let ntiles = (P.natoms + 63u) / 64u;
  for (var t = 0u; t < ntiles; t = t + 1u) {
    let ai = t * 64u + li;
    if (ai < P.natoms) { tile[li] = atoms[ai]; tel[li] = el[ai]; } else { tile[li] = vec4<f32>(0.0); tel[li] = 0u; }
    workgroupBarrier();
    if (valid) {
      let lim = min(64u, P.natoms - t * 64u);
      for (var m = 0u; m < lim; m = m + 1u) {
        let a = tile[m];
        let f = fe[idx * P.nel + tel[m]] * exp(-0.25 * a.w * h.w);
        let ph = TAU * fract(dot(h.xyz, a.xyz));
        G = G + f * vec2<f32>(cos(ph), sin(ph));
      }
    }
    workgroupBarrier();
  }
  if (valid) { outv[idx] = G; }
}`;

async function createGPUBackend(log) {
  const nav = typeof navigator !== 'undefined' ? navigator : null;
  if (!nav || !nav.gpu) return null;
  let adapter;
  try { adapter = await nav.gpu.requestAdapter({ powerPreference: 'high-performance' }); } catch (e) { return null; }
  if (!adapter) return null;
  const want = Math.min(adapter.limits.maxStorageBufferBindingSize, 1024 * 1024 * 1024);
  const device = await adapter.requestDevice({
    requiredLimits: { maxStorageBufferBindingSize: want, maxBufferSize: Math.min(adapter.limits.maxBufferSize, 1024 * 1024 * 1024) },
  });
  let lost = false;
  device.lost.then((info) => { lost = true; if (log) log('GPU lost: ' + (info.message || info.reason)); });
  const errors = [];
  device.addEventListener && device.addEventListener('uncapturederror', (e) => errors.push(e.error.message));
  const info = adapter.info || {};
  const U = GPUBufferUsage;
  const mk = (code) => device.createComputePipeline({ layout: 'auto', compute: { module: device.createShaderModule({ code }), entryPoint: 'main' } });
  const pipes = { grid: mk(WGSL_GRID), rot: mk(WGSL_ROT), sf: mk(WGSL_SF), tf: mk(WGSL_TF), pose: mk(WGSL_POSE), fc: mk(WGSL_FC) };
  const cache = new WeakMap();
  const align = (n) => Math.max(16, Math.ceil(n / 16) * 16);
  function storage(arr) {
    let b = cache.get(arr);
    if (!b) {
      b = device.createBuffer({ size: align(arr.byteLength), usage: U.STORAGE | U.COPY_DST | U.COPY_SRC });
      device.queue.writeBuffer(b, 0, arr.buffer, arr.byteOffset, arr.byteLength);
      cache.set(arr, b);
    }
    return b;
  }
  function temp(arr) {
    const b = device.createBuffer({ size: align(arr.byteLength), usage: U.STORAGE | U.COPY_DST });
    device.queue.writeBuffer(b, 0, arr.buffer, arr.byteOffset, arr.byteLength);
    return b;
  }
  function uniform(words) { // [{u: n} | {f: x}]
    const ab = new ArrayBuffer(align(words.length * 4));
    const u = new Uint32Array(ab), f = new Float32Array(ab);
    words.forEach((w, i) => { if ('u' in w) u[i] = w.u; else f[i] = w.f; });
    const b = device.createBuffer({ size: ab.byteLength, usage: U.UNIFORM | U.COPY_DST });
    device.queue.writeBuffer(b, 0, ab);
    return b;
  }
  function outBuf(bytes) { return device.createBuffer({ size: align(bytes), usage: U.STORAGE | U.COPY_SRC }); }
  async function readback(buf, bytes) {
    const rb = device.createBuffer({ size: align(bytes), usage: U.MAP_READ | U.COPY_DST });
    const enc = device.createCommandEncoder();
    enc.copyBufferToBuffer(buf, 0, rb, 0, align(bytes));
    device.queue.submit([enc.finish()]);
    await rb.mapAsync(GPUMapMode.READ);
    const out = new Float32Array(rb.getMappedRange().slice(0, bytes));
    rb.unmap(); rb.destroy();
    if (errors.length) throw new Error('WebGPU error: ' + errors.join('; '));
    if (lost) throw new Error('The GPU device was lost during the calculation.');
    return out;
  }
  function dispatch(pipe, uni, bufs, nWG) {
    const entries = [{ binding: 0, resource: { buffer: uni } }].concat(bufs.map((b, i) => ({ binding: i + 1, resource: { buffer: b } })));
    const bg = device.createBindGroup({ layout: pipe.getBindGroupLayout(0), entries });
    const enc = device.createCommandEncoder();
    const pass = enc.beginComputePass();
    pass.setPipeline(pipe); pass.setBindGroup(0, bg);
    const x = Math.min(nWG, 65535), y = Math.ceil(nWG / x);
    pass.dispatchWorkgroups(x, y);
    pass.end();
    device.queue.submit([enc.finish()]);
  }
  async function chunked(total, chunk, fn, progress) {
    for (let off = 0, i = 0; off < total; off += chunk, i++) {
      fn(off, Math.min(chunk, total - off));
      if (i % 4 === 3) { await device.queue.onSubmittedWorkDone(); if (progress) await progress(Math.min(1, (off + chunk) / total)); }
    }
    await device.queue.onSubmittedWorkDone();
  }
  return {
    name: 'WebGPU', adapterName: [info.vendor, info.architecture, info.device, info.description].filter(Boolean).join(' ') || 'GPU',
    async intensityGrid(model, spec, progress) {
      const { n, dq, c, qmax } = spec;
      const total = n * n * n;
      const g = outBuf(total * 4);
      const atoms = storage(model.xyzw);
      const chunk = Math.max(64, Math.floor(4e8 / Math.max(1, model.natoms) / 64) * 64);
      await chunked(total, chunk, (off, cnt) => {
        const uni = uniform([{ u: off }, { u: cnt }, { u: n }, { u: model.natoms }, { f: dq }, { f: c }, { f: qmax * qmax }, { f: 0 }]);
        dispatch(pipes.grid, uni, [atoms, g], Math.ceil(cnt / 64));
      }, progress);
      return { gpu: g, n, dq, c };
    },
    async rotationScores(grid, refl, quats, progress) {
      const nq = quats.length / 4;
      const out = outBuf(nq * 4);
      const qb = temp(quats);
      const pb = storage(refl.pRF), rb = storage(refl.rd);
      const chunk = Math.max(256, Math.floor(6e8 / (refl.nr * refl.nU * 8)));
      await chunked(nq, chunk, (off, cnt) => {
        const uni = uniform([{ u: off }, { u: cnt }, { u: grid.n }, { u: refl.nr }, { u: refl.nU }, { u: 0 }, { u: 0 }, { u: 0 },
          { f: grid.c }, { f: 1 / grid.dq }, { f: refl.sw }, { f: refl.swy }, { f: refl.swyy }, { f: 0 }, { f: 0 }, { f: 0 }]);
        dispatch(pipes.rot, uni, [grid.gpu, pb, rb, qb, out], cnt);
      }, progress);
      const res = await readback(out, nq * 4);
      out.destroy(); qb.destroy();
      return res;
    },
    async modelSF(model, refl, q) {
      const total = refl.nr * refl.nOps;
      const out = outBuf(total * 8);
      const uni = uniform([{ u: 0 }, { u: total }, { u: model.natoms }, { u: 0 }, { f: q[1] }, { f: q[2] }, { f: q[3] }, { f: q[0] }]);
      dispatch(pipes.sf, uni, [storage(model.xyzw), storage(refl.pAll), out], Math.ceil(total / 64));
      const res = await readback(out, total * 8);
      out.destroy();
      return res;
    },
    async translationScores(refl, c, ff, box, progress) {
      const [nx, ny, nz] = box.count, total = nx * ny * nz;
      const out = outBuf(total * 4);
      const cb = temp(c), fb = temp(ff || new Float32Array(refl.nr * 2));
      const ab = storage(refl.aAll), rb = storage(refl.rd);
      const chunk = Math.max(256, Math.floor(4e8 / (refl.nr * refl.nOps)));
      await chunked(total, chunk, (off, cnt) => {
        const uni = uniform([{ u: off }, { u: cnt }, { u: refl.nr }, { u: refl.nOps }, { u: nx }, { u: ny }, { u: nz }, { u: box.full[0] },
          { u: box.full[1] }, { u: box.full[2] }, { u: 0 }, { u: 0 }, { f: refl.sw }, { f: refl.swy }, { f: refl.swyy }, { f: 0 }]);
        dispatch(pipes.tf, uni, [ab, cb, fb, rb, out], cnt);
      }, progress);
      const res = await readback(out, total * 4);
      out.destroy(); cb.destroy(); fb.destroy();
      return res;
    },
    async poseScores(model, refl, poses, ff) {
      const np = poses.length;
      const out = outBuf(np * 4);
      const pb = temp(packPoses(poses)), fb = temp(ff || new Float32Array(refl.nr * 2));
      const per = refl.nr * refl.nOps * model.natoms;
      const chunk = Math.max(1, Math.floor(1.5e9 / per));
      await chunked(np, chunk, (off, cnt) => {
        const uni = uniform([{ u: off }, { u: cnt }, { u: refl.nr }, { u: refl.nOps }, { u: model.natoms }, { u: 0 }, { u: 0 }, { u: 0 },
          { f: refl.sw }, { f: refl.swy }, { f: refl.swyy }, { f: 0 }]);
        dispatch(pipes.pose, uni, [pb, storage(refl.pAll), storage(refl.aAll), storage(model.xyzw), fb, storage(refl.rd), out], cnt);
      });
      const res = await readback(out, np * 4);
      out.destroy(); pb.destroy(); fb.destroy();
      return res;
    },
    async fcalc(hs, atoms, el, fe, nel, progress) {
      const nr = hs.length / 4, na = atoms.length / 4;
      const out = outBuf(nr * 8);
      const hb = temp(hs), ab = temp(atoms), eb = temp(el), fb = temp(fe);
      const chunk = Math.max(64, Math.floor(3e8 / Math.max(1, na) / 64) * 64);
      await chunked(nr, chunk, (off, cnt) => {
        const uni = uniform([{ u: off }, { u: cnt }, { u: na }, { u: nel }]);
        dispatch(pipes.fc, uni, [hb, ab, eb, fb, out], Math.ceil(cnt / 64));
      }, progress);
      const res = await readback(out, nr * 8);
      out.destroy(); hb.destroy(); ab.destroy(); eb.destroy(); fb.destroy();
      return res;
    },
    destroy() { device.destroy(); },
  };
}

// ------------------------------------------------------------------ caixa de busca da translação
function searchBox(sym, cell, spacing, firstCopy) {
  // Para a 1ª cópia, a origem é livre: eixos polares (S·e = e para todo S) não precisam de busca e
  // deslocamentos de origem permitidos ((S−I)·o inteiro) reduzem o intervalo de cada eixo.
  const fr = [1, 1, 1];
  if (firstCopy) {
    for (let i = 0; i < 3; i++) {
      const polar = sym.ops.every((op) => [0, 1, 2].every((r) => Math.abs(op.R[r * 3 + i] - (r === i ? 1 : 0)) < 1e-6));
      if (polar) { fr[i] = 0; continue; }
      for (const f of [1 / 6, 1 / 4, 1 / 3, 1 / 2, 1]) {
        const ok = sym.ops.every((op) => [0, 1, 2].every((r) => {
          const v = (op.R[r * 3 + i] - (r === i ? 1 : 0)) * f;
          return Math.abs(v - Math.round(v)) < 1e-6;
        }));
        if (ok) { fr[i] = f; break; }
      }
    }
  }
  const full = [], count = [];
  for (let i = 0; i < 3; i++) {
    const den = fr[i] > 0 ? Math.round(1 / fr[i]) : 1;
    let N = Math.max(4, Math.ceil(cell.params[i] / spacing));
    N = Math.ceil(N / den) * den;
    full.push(N); count.push(fr[i] > 0 ? Math.round(N * fr[i]) : 1);
  }
  return { full, count, frac: fr, total: count[0] * count[1] * count[2] };
}

// ------------------------------------------------------------------ utilidades do pipeline
function stats(arr) {
  let s = 0, s2 = 0; const n = arr.length;
  for (let i = 0; i < n; i++) { s += arr[i]; s2 += arr[i] * arr[i]; }
  const m = s / n; return { mean: m, sd: Math.sqrt(Math.max(s2 / n - m * m, 1e-20)) };
}

function poseF(c, refl, t) { // F(h) de uma pose a partir de c = modelSF(R)
  const { nr, nOps, aAll } = refl;
  const F = new Float32Array(2 * nr);
  for (let r = 0; r < nr; r++) {
    let Fr = 0, Fi = 0;
    for (let k = 0; k < nOps; k++) {
      const i = r * nOps + k;
      const ph = TAU * (aAll[i * 4] * t[0] + aAll[i * 4 + 1] * t[1] + aAll[i * 4 + 2] * t[2]);
      const cs = Math.cos(ph), sn = Math.sin(ph);
      Fr += c[2 * i] * cs - c[2 * i + 1] * sn; Fi += c[2 * i] * sn + c[2 * i + 1] * cs;
    }
    F[2 * r] = Fr; F[2 * r + 1] = Fi;
  }
  return F;
}
async function fixedF(backend, model, refl, poses) {
  const F = new Float32Array(2 * refl.nr);
  for (const p of poses) {
    const c = await backend.modelSF(model, refl, p.q);
    const f = poseF(c, refl, p.t);
    for (let i = 0; i < F.length; i++) F[i] += f[i];
  }
  return F;
}

function pickRotationPeaks(quatList, scores, sym, nPeaks, minAngle) {
  const order = Array.from(scores.keys()).sort((a, b) => scores[b] - scores[a]);
  const acc = [];
  for (const idx of order) {
    if (acc.length >= nPeaks) break;
    const R = quatToMat(quatList[idx]);
    let ok = true;
    for (const a of acc) {
      for (const Sc of sym.cart) { if (rotAngle(R, M3.mul(Sc, a.R)) < minAngle) { ok = false; break; } }
      if (!ok) break;
    }
    if (ok) acc.push({ q: quatList[idx], R, score: scores[idx], index: idx });
  }
  return acc;
}

function pickTranslationPeaks(tf, box, cell, nPeaks, minDist) {
  const [nx, ny, nz] = box.count, [Nx, Ny, Nz] = box.full, per = box.frac;
  const at = (u, v, w) => tf[(((u + nx) % nx) * ny + ((v + ny) % ny)) * nz + ((w + nz) % nz)];
  const peaks = [];
  for (let u = 0; u < nx; u++) for (let v = 0; v < ny; v++) for (let w = 0; w < nz; w++) {
    const val = at(u, v, w);
    let isMax = true;
    for (let du = -1; du <= 1 && isMax; du++) for (let dv = -1; dv <= 1 && isMax; dv++) for (let dw = -1; dw <= 1; dw++) {
      if (!du && !dv && !dw) continue;
      if (at(u + du, v + dv, w + dw) > val) { isMax = false; break; }
    }
    if (isMax) peaks.push({ t: [u / Nx, v / Ny, w / Nz], score: val });
  }
  peaks.sort((a, b) => b.score - a.score);
  const acc = [];
  for (const p of peaks) {
    if (acc.length >= nPeaks) break;
    const far = acc.every((a) => {
      const d = p.t.map((x, i) => { if (!per[i]) return 0; const y = (x - a.t[i]) / per[i]; return (y - Math.round(y)) * per[i]; });
      const c = M3.vec(cell.O, d);
      return Math.hypot(c[0], c[1], c[2]) > minDist;
    });
    if (far) acc.push(p);
  }
  return acc;
}

function moleculeCA(model, pose, cell) { // posições fracionárias dos CA
  const R = quatToMat(pose.q), MR = M3.mul(cell.M, R);
  const ca = model.ca, n = ca.length / 3;
  const out = new Float64Array(n * 3);
  for (let i = 0; i < n; i++) {
    const v = M3.vec(MR, [ca[i * 3], ca[i * 3 + 1], ca[i * 3 + 2]]);
    out[i * 3] = v[0] + pose.t[0]; out[i * 3 + 1] = v[1] + pose.t[1]; out[i * 3 + 2] = v[2] + pose.t[2];
  }
  return out;
}
function symCopy(fr, op) {
  const n = fr.length / 3, out = new Float64Array(fr.length), S = op.R;
  for (let i = 0; i < n; i++) {
    const x = fr[i * 3], y = fr[i * 3 + 1], z = fr[i * 3 + 2];
    out[i * 3] = S[0] * x + S[1] * y + S[2] * z + op.t[0];
    out[i * 3 + 1] = S[3] * x + S[4] * y + S[5] * z + op.t[1];
    out[i * 3 + 2] = S[6] * x + S[7] * y + S[8] * z + op.t[2];
  }
  return out;
}
function packingClash(model, pose, fixedPoses, cell, sym, cutoff = 3.0) {
  const ref = moleculeCA(model, pose, cell);
  const others = [];
  sym.ops.forEach((op, k) => {
    const isId = op.R.every((v, i) => Math.abs(v - (i % 4 === 0 ? 1 : 0)) < 1e-6) && op.t.every((v) => Math.abs(v - Math.round(v)) < 1e-6);
    if (!isId) others.push(symCopy(ref, op));
    for (const fp of fixedPoses) others.push(symCopy(moleculeCA(model, fp, cell), op));
  });
  // hash espacial simples em coordenadas cartesianas
  const cut2 = cutoff * cutoff, O = cell.O;
  const nref = ref.length / 3;
  const pts = [];
  for (const arr of others) for (let i = 0; i < arr.length; i += 3) {
    const f = [arr[i] - Math.floor(arr[i]), arr[i + 1] - Math.floor(arr[i + 1]), arr[i + 2] - Math.floor(arr[i + 2])];
    pts.push(f);
  }
  let clash = 0;
  for (let i = 0; i < nref; i++) {
    const u = [ref[i * 3], ref[i * 3 + 1], ref[i * 3 + 2]];
    let hit = false;
    for (let j = 0; j < pts.length && !hit; j++) {
      const d0 = u[0] - pts[j][0], d1 = u[1] - pts[j][1], d2 = u[2] - pts[j][2];
      const r0 = d0 - Math.round(d0), r1 = d1 - Math.round(d1), r2 = d2 - Math.round(d2);
      const x = O[0] * r0 + O[1] * r1 + O[2] * r2, y = O[4] * r1 + O[5] * r2, z = O[8] * r2;
      if (x * x + y * y + z * z < cut2) hit = true;
    }
    if (hit) clash++;
  }
  return clash / nref;
}

function perturbPose(pose, axis, ang, dt, cell) {
  let q = pose.q, t = pose.t.slice();
  if (ang) q = matToQuat(M3.mul(axisRot(axis, ang), quatToMat(q)));
  if (dt) { const e = [0, 0, 0]; e[axis] = dt; const f = M3.vec(cell.M, e); t = [t[0] + f[0], t[1] + f[1], t[2] + f[2]]; }
  return { q, t };
}

async function refinePose(backend, model, refl, pose, ff, cell, opts = {}) {
  let cur = { q: pose.q.slice(), t: pose.t.slice() };
  let best = (await backend.poseScores(model, refl, [cur], ff))[0];
  const start = best;
  let ang = opts.ang0 || 1.5, dt = opts.dt0 || 0.6;
  const maxIter = opts.maxIter || 60;
  for (let it = 0; it < maxIter && ang > 0.04; it++) {
    const cand = [];
    for (let ax = 0; ax < 3; ax++) for (const s of [1, -1]) {
      cand.push(perturbPose(cur, ax, s * ang, 0, cell));
      cand.push(perturbPose(cur, ax, 0, s * dt, cell));
    }
    const sc = await backend.poseScores(model, refl, cand, ff);
    let bi = -1;
    for (let i = 0; i < sc.length; i++) if (sc[i] > best + 1e-6) { best = sc[i]; bi = i; }
    if (bi >= 0) cur = cand[bi]; else { ang /= 2; dt /= 2; }
    if (opts.tick) await opts.tick();
  }
  return { pose: cur, cc: best, cc0: start };
}

async function refineRotation(backend, grid, refl, q, score, step) {
  let cur = q, best = score, ang = step / 2;
  while (ang > step / 16) {
    const cand = [];
    for (let ax = 0; ax < 3; ax++) for (const s of [1, -1]) cand.push(matToQuat(M3.mul(axisRot(ax, s * ang), quatToMat(cur))));
    const sc = await backend.rotationScores(grid, refl, packQuats(cand));
    let bi = -1;
    for (let i = 0; i < sc.length; i++) if (sc[i] > best + 1e-7) { best = sc[i]; bi = i; }
    if (bi >= 0) cur = cand[bi]; else ang /= 2;
  }
  return { q: cur, score: best };
}

function nearestEquivalent(pose, ref, cell, sym) {
  // escolhe a cópia simétrica (com translação de rede) mais próxima da referência (montagem compacta)
  let best = null;
  const R = quatToMat(pose.q);
  sym.ops.forEach((op) => {
    const Sc = M3.mul(M3.mul(cell.O, op.R), cell.M);
    const t = M3.vec(op.R, pose.t).map((v, i) => v + op.t[i]);
    const d = t.map((v, i) => v - ref[i]);
    const L = d.map(Math.round);
    const tt = t.map((v, i) => v - L[i]);
    const c = M3.vec(cell.O, tt.map((v, i) => v - ref[i]));
    const dist = Math.hypot(c[0], c[1], c[2]);
    if (!best || dist < best.dist) best = { dist, pose: { q: matToQuat(M3.mul(Sc, R)), t: tt } };
  });
  return best.pose;
}

function matthews(cell, nOps, mass) {
  const rows = [];
  for (let n = 1; n <= 8; n++) {
    const vm = cell.volume / (nOps * mass * n);
    const solv = 1 - 1.23 / vm;
    if (solv < 0.15) break;
    rows.push({ n, vm, solvent: solv });
  }
  return rows;
}

const tick = () => new Promise((r) => setTimeout(r, 0));

// ------------------------------------------------------------------ pipeline principal
async function runMR(data, model, opts, backend, ui = {}) {
  const log = ui.log || (() => {});
  const stage = ui.stage || (() => {});
  const progress = ui.progress || (async () => {});
  const isCPU = backend.name === 'CPU';
  const t0 = Date.now();
  const elapsed = () => ((Date.now() - t0) / 1000).toFixed(1) + ' s';
  const rms = opts.rms != null ? opts.rms : chothiaLeskRms((opts.identity || 40) / 100);
  const refl = prepareReflections(data, { dlow: opts.dlow, dhigh: opts.dhigh, rms, maxRefl: opts.maxRefl || (isCPU ? 4000 : 0) });
  const { sym } = refl;
  const cell = data.cell;
  const reflRef = isCPU && refl.nr > 1500 ? prepareReflections(data, { dlow: opts.dlow, dhigh: opts.dhigh, rms, maxRefl: 1500 }) : refl;
  log(`Space group ${data.spgName} · ${sym.nOps} operators · cell ${cell.params.map((v) => v.toFixed(2)).join(' ')}`);
  log(`Reflections: ${refl.nr} used (${refl.nTotal} in ${refl.resRange[0].toFixed(1)}–${refl.resRange[1].toFixed(2)} Å) · expected model RMSD ${rms.toFixed(2)} Å`);
  log(`Model: ${model.natoms} atoms, ${model.nres} residues, radius ${model.radius.toFixed(1)} Å`);
  const mt = matthews(cell, sym.nOps, opts.mass || model.mass);
  log('Matthews: ' + mt.map((r) => `${r.n} cop${r.n > 1 ? 'ies' : 'y'} → Vm ${r.vm.toFixed(2)}, solvent ${(100 * r.solvent).toFixed(0)}%`).join(' · '));

  // --- função de rotação
  stage('Model intensity grid');
  const spec = gridSpec(model, opts.dhigh, isCPU ? 101 : 181);
  log(`|Fm|² grid: ${spec.n}³ points (Δq = ${spec.dq.toFixed(4)} Å⁻¹, oversampling ${spec.oversample.toFixed(2)})`);
  const grid = await backend.intensityGrid(model, spec, (f) => progress(0.12 * f));
  let step = opts.rotStep;
  if (!step) {
    step = 2 * Math.asin(Math.min(0.5, opts.dhigh / (4 * model.rmsRadius * 1.3))) / D2R;
    step = Math.max(isCPU ? 9 : 4, Math.min(12, step));
  }
  const rots = rotationsForStep(step);
  stage(`Rotation function (${rots.length.toLocaleString('en-US')} orientations)`);
  log(`Rotation function: ${step.toFixed(1)}° step, ${rots.length} orientations (super-Fibonacci sampling)`);
  const rf = await backend.rotationScores(grid, refl, packQuats(rots), (f) => progress(0.12 + 0.25 * f));
  const rfs = stats(rf);
  // histograma dos Z da função de rotação (para o gráfico da interface)
  const rfHist = { z0: -5, dz: 0.25, counts: new Array(80).fill(0) };
  for (let i = 0; i < rf.length; i++) { const b = Math.floor(((rf[i] - rfs.mean) / rfs.sd - rfHist.z0) / rfHist.dz); if (b >= 0 && b < 80) rfHist.counts[b]++; }
  const nRot = opts.nRotPeaks || (isCPU ? 5 : 10);
  const raw = pickRotationPeaks(rots, rf, sym, 2 * nRot, step * 1.5);
  for (const p of raw) { const r = await refineRotation(backend, grid, refl, p.q, p.score, step); p.q = r.q; p.score = r.score; p.R = quatToMat(r.q); }
  raw.sort((a, b) => b.score - a.score);
  // re-agrupa: picos vizinhos podem convergir para a mesma orientação
  let peaks = [];
  for (const p of raw) {
    if (peaks.length >= nRot) break;
    if (peaks.every((a) => sym.cart.every((Sc) => rotAngle(p.R, M3.mul(Sc, a.R)) > step))) peaks.push(p);
  }
  peaks.forEach((p) => { p.z = (p.score - rfs.mean) / rfs.sd; p.euler = matToEulerZYZ(p.R); });
  log(`RF: mean ${rfs.mean.toFixed(4)}, sd ${rfs.sd.toFixed(4)} · peaks: ` + peaks.map((p) => `Z=${p.z.toFixed(1)}`).join(', ') + ` · ${elapsed()}`);
  if (grid.gpu) grid.gpu.destroy();

  // --- funções de translação e posicionamento das cópias
  const nCopies = opts.copies || 1;
  const placed = [];
  const solutions = [];
  const spacing = opts.dhigh / (isCPU ? 2.5 : 3);
  const tfPerRot = opts.nTransPeaks || 3;
  let lastTF = null;
  for (let copy = 0; copy < nCopies; copy++) {
    const ff = placed.length ? await fixedF(backend, model, refl, placed.map((p) => p.pose)) : null;
    const ccFixed = ff ? ccOfF(ff, refl) : 0;
    const cands = [];
    const box = searchBox(sym, cell, spacing, copy === 0);
    log(`Copy ${copy + 1}: translation search on ${box.count.join('×')} points` + (copy === 0 ? ` (range per axis: ${box.frac.map((f) => (f ? (f === 1 ? '1' : '1/' + Math.round(1 / f)) : 'polar')).join(', ')})` : ' (whole cell)'));
    for (let pi = 0; pi < peaks.length; pi++) {
      const p = peaks[pi];
      stage(`Copy ${copy + 1}/${nCopies} · translation for rotation ${pi + 1}/${peaks.length}`);
      const c = await backend.modelSF(model, refl, p.q);
      if (sym.nOps === 1 && copy === 0) {
        cands.push({ q: p.q, t: [0, 0, 0], tfScore: 0, tfz: 0, rf: p, tfGrid: null });
        continue;
      }
      const base = 0.37 + 0.45 * (copy + pi / peaks.length) / nCopies;
      const tf = await backend.translationScores(refl, c, ff, box, (f) => progress(base + 0.45 / nCopies / peaks.length * f));
      const ts = stats(tf);
      const tp = pickTranslationPeaks(tf, box, cell, tfPerRot, 3.0);
      for (const t of tp) cands.push({ q: p.q, t: t.t, tfScore: t.score, tfz: (t.score - ts.mean) / ts.sd, rf: p, tfGrid: { data: tf, box, mean: ts.mean, sd: ts.sd } });
      await tick();
    }
    // empacotamento
    for (const cnd of cands) cnd.clash = packingClash(model, cnd, placed.map((p) => p.pose), cell, sym);
    const maxClash = opts.maxClash != null ? opts.maxClash : 0.10;
    let good = cands.filter((c) => c.clash <= maxClash);
    if (!good.length) { log(`Copy ${copy + 1}: every candidate failed the packing test; keeping the three with fewest clashes.`); good = cands.slice().sort((a, b) => a.clash - b.clash).slice(0, 3); }
    good.sort((a, b) => (b.tfz - a.tfz) || (b.tfScore - a.tfScore));
    // candidato com sinal muito mais forte que todos os aceitos, mas rejeitado pelo empacotamento: refina mesmo assim, com aviso
    const bestGood = good.length ? good[0].tfz : 0;
    const strongRejected = cands.filter((c) => c.clash > maxClash && c.tfz >= 8 && c.tfz > 1.5 * bestGood).sort((a, b) => b.tfz - a.tfz);
    if (strongRejected.length) {
      const c = strongRejected[0];
      log(`Warning: a candidate with TFZ ${c.tfz.toFixed(1)} has ${(100 * c.clash).toFixed(0)}% of CA atoms clashing; refining it anyway. Consider trimming loops or flexible regions of the model.`);
      good.unshift(c);
    }
    if (opts.verbose) for (const c of cands) log(`   candidate  RFZ ${c.rf.z.toFixed(1).padStart(5)}  TFZ ${c.tfz.toFixed(1).padStart(5)}  CC ${c.tfScore.toFixed(3)}  clashes ${(100 * c.clash).toFixed(0).padStart(3)}%  t = (${c.t.map((v) => v.toFixed(3)).join(', ')})`);
    const toRefine = good.slice(0, opts.nRefine || (isCPU ? 3 : 6));
    stage(`Copy ${copy + 1}/${nCopies} · rigid-body refinement`);
    for (const cnd of toRefine) {
      const ffr = placed.length && reflRef !== refl ? await fixedF(backend, model, reflRef, placed.map((p) => p.pose)) : ff;
      const r = await refinePose(backend, model, reflRef, { q: cnd.q, t: cnd.t }, ffr, cell, { maxIter: isCPU ? 25 : 60, tick });
      cnd.refined = r.pose;
      cnd.cc = reflRef === refl ? r.cc : (await backend.poseScores(model, refl, [r.pose], ff))[0];
      cnd.clashRef = packingClash(model, r.pose, placed.map((p) => p.pose), cell, sym);
    }
    toRefine.sort((a, b) => b.cc - a.cc);
    const best = toRefine[0];
    const pose = placed.length ? nearestEquivalent(best.refined, placed[0].pose.t, cell, sym) : { q: best.refined.q, t: best.refined.t.map((v) => v - Math.floor(v)) };
    const sol = {
      copy: copy + 1, pose, rfz: best.rf.z, rfScore: best.rf.score, tfz: best.tfz, tfScore: best.tfScore,
      cc: best.cc, ccFixed, clash: best.clashRef, euler: matToEulerZYZ(quatToMat(pose.q)),
      alternatives: toRefine.slice(1).map((c) => ({ cc: c.cc, tfz: c.tfz, rfz: c.rf.z })),
    };
    sol.verdict = verdict(sol, copy, sym);
    placed.push(sol);
    solutions.push(sol);
    lastTF = best.tfGrid ? { ...best.tfGrid, peak: best.t } : null;
    log(`Copy ${copy + 1}: RFZ ${sol.rfz.toFixed(1)} · TFZ ${sol.tfz.toFixed(1)} · CC ${ccFixed.toFixed(3)} → ${sol.cc.toFixed(3)} · clashes ${(100 * sol.clash).toFixed(1)}% · ${sol.verdict.label} · ${elapsed()}`);
    await tick();
  }

  // --- refinamento conjunto final
  if (placed.length > 1) {
    stage('Joint refinement of all copies');
    for (let i = 0; i < placed.length; i++) {
      const others = placed.filter((_, j) => j !== i).map((p) => p.pose);
      const ff = await fixedF(backend, model, reflRef, others);
      const r = await refinePose(backend, model, reflRef, placed[i].pose, ff, cell, { ang0: 0.5, dt0: 0.2, maxIter: isCPU ? 10 : 30, tick });
      placed[i].pose = r.pose;
    }
  }
  const ffAll = await fixedF(backend, model, refl, placed.map((p) => p.pose));
  const ccFinal = ccOfF(ffAll, refl);
  progress(1);
  log(`Final CC (all copies): ${ccFinal.toFixed(3)} · total time ${elapsed()} · ${backend.name} backend`);
  const pdb = writePDB(model, placed.map((p) => p.pose), cell, data.spgName, [
    'Sextant MR beta ' + MR_VERSION + ' (Echo Life Sciences) - molecular replacement',
    `final CC ${ccFinal.toFixed(3)}; ` + placed.map((p) => `copy ${p.copy}: RFZ ${p.rfz.toFixed(1)} TFZ ${p.tfz.toFixed(1)}`).join('; '),
  ]);
  return {
    solutions, ccFinal, pdb, lastTF, rotationPeaks: peaks.map((p) => ({ z: p.z, score: p.score, euler: p.euler })),
    rfStats: rfs, rfHist, refl: { nr: refl.nr, res: refl.resRange }, rms, matthews: mt, step, nRot: rots.length, time: (Date.now() - t0) / 1000,
  };
}

function verdict(sol, copy, sym) {
  if (sym.nOps === 1 && copy === 0) {
    return sol.rfz > 5 ? { level: 2, label: 'probable (P1: only the rotation is informative)' } : { level: 0, label: 'uncertain (P1)' };
  }
  if (sol.tfz >= 8 && sol.clash <= 0.05) return { level: 3, label: 'clear solution' };
  if (sol.tfz >= 6) return { level: 2, label: 'probable' };
  if (sol.tfz >= 5) return { level: 1, label: 'possible' };
  return { level: 0, label: 'uncertain' };
}

// ------------------------------------------------------------------ dados sintéticos (demo e testes)
function syntheticProtein(seed = 7) {
  const rng = mulberry32(seed);
  const helices = [
    [0, 0, 0, 0.1, 0.05, 1, 22], [10, 1.5, 2, -0.15, 0.1, -1, 18], [-9.5, 3, -1, 0.2, -0.1, 1, 20],
    [2, 10, 3, 0.05, 0.25, -1, 16], [-3, -10, 1, -0.2, 0.0, 1, 24], [9, -8.5, -4, 0.1, -0.2, -1, 14],
    [-7, 9, 8, 0.3, 0.1, 1, 12], [16, 9, -2, -0.1, 0.3, 1, 10],
  ];
  const resNames = ['ALA', 'SER', 'VAL', 'LEU', 'ILE', 'PHE', 'LYS', 'GLU', 'ARG', 'TYR'];
  const atoms = [];
  let resSeq = 1;
  const addRes = (bb, cbDir) => {
    const nSide = Math.floor(rng() * 6);
    const rn = resNames[Math.min(9, nSide + Math.floor(rng() * 4))];
    const names = ['N', 'CA', 'C', 'O'];
    names.forEach((nm, i) => atoms.push({ name: nm, resName: rn, chain: 'A', resSeq, x: bb[i][0], y: bb[i][1], z: bb[i][2], element: nm[0], b: 20, occ: 1, het: false, altLoc: ' ', iCode: ' ' }));
    let p = bb[1].map((v, i) => v + 1.53 * cbDir[i]);
    atoms.push({ name: 'CB', resName: rn, chain: 'A', resSeq, x: p[0], y: p[1], z: p[2], element: 'C', b: 25, occ: 1, het: false, altLoc: ' ', iCode: ' ' });
    const sideNames = ['CG', 'CD', 'CE', 'CZ', 'NH'];
    for (let s = 0; s < nSide; s++) {
      const d = cbDir.map((v) => v + 0.6 * gauss(rng));
      const n = Math.hypot(...d);
      p = p.map((v, i) => v + 1.5 * d[i] / n);
      const el = s === nSide - 1 && rng() < 0.4 ? (rng() < 0.5 ? 'O' : 'N') : 'C';
      atoms.push({ name: el === 'C' ? sideNames[s] : el + 'Z', resName: rn, chain: 'A', resSeq, x: p[0], y: p[1], z: p[2], element: el, b: 30, occ: 1, het: false, altLoc: ' ', iCode: ' ' });
    }
    resSeq++;
  };
  let prevEnd = null;
  for (const [cx, cy, cz, tx, ty, dir, len] of helices) {
    // eixo da hélice
    let ax = [tx, ty, dir]; const an = Math.hypot(...ax); ax = ax.map((v) => v / an);
    let u = Math.abs(ax[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
    const dot = u[0] * ax[0] + u[1] * ax[1] + u[2] * ax[2];
    u = u.map((v, i) => v - dot * ax[i]); const un = Math.hypot(...u); u = u.map((v) => v / un);
    const vv = [ax[1] * u[2] - ax[2] * u[1], ax[2] * u[0] - ax[0] * u[2], ax[0] * u[1] - ax[1] * u[0]];
    const start = [cx, cy, cz].map((v, i) => v - ax[i] * len * 0.75);
    const pos = (r, th, z) => start.map((s, i) => s + r * Math.cos(th) * u[i] + r * Math.sin(th) * vv[i] + z * ax[i]);
    const hstart = pos(2.3, 0, 0);
    if (prevEnd) { // alça
      const nl = Math.max(2, Math.round(Math.hypot(...hstart.map((v, i) => v - prevEnd[i])) / 3.3));
      const bulge = [gauss(rng), gauss(rng), gauss(rng)].map((v) => v * 3);
      for (let k = 1; k < nl; k++) {
        const f = k / nl, s = Math.sin(Math.PI * f);
        const ca = prevEnd.map((v, i) => v + (hstart[i] - v) * f + bulge[i] * s);
        const jit = () => ca.map((v) => v + 1.2 * gauss(rng));
        addRes([jit(), ca, jit(), jit()], [gauss(rng), gauss(rng), gauss(rng)].map((v) => v / 1.7));
      }
    }
    for (let i = 0; i < len; i++) {
      const th = i * 100 * D2R, z = i * 1.5;
      const bb = [pos(1.55, th - 28 * D2R, z - 0.84), pos(2.3, th, z), pos(1.67, th + 28 * D2R, z + 0.8), pos(1.95, th + 40 * D2R, z + 1.9)];
      const out = pos(1, th, z).map((v, k) => v - start[k] - z * ax[k]);
      addRes(bb, out.map((v, k) => 0.85 * v - 0.35 * ax[k]));
    }
    prevEnd = pos(2.3, (len - 1) * 100 * D2R, (len - 1) * 1.5);
  }
  atoms.forEach((a, i) => { a.serial = i + 1; a.rawName = null; });
  return atoms;
}

function perturbModel(atoms, seed, opts = {}) {
  // cria um "modelo homólogo": deslocamentos por segmento, ruído atômico, cadeias laterais trocadas e uma alça removida
  const rng = mulberry32(seed);
  const segLen = 20, noise = opts.noise != null ? opts.noise : 0.45, segShift = opts.segShift != null ? opts.segShift : 0.6;
  const shifts = new Map();
  const out = [];
  const nres = atoms[atoms.length - 1].resSeq;
  const delStart = Math.floor(nres * 0.55), delLen = opts.deleteLoop != null ? opts.deleteLoop : 8;
  for (const a of atoms) {
    if (a.resSeq >= delStart && a.resSeq < delStart + delLen) continue;
    const seg = Math.floor(a.resSeq / segLen);
    if (!shifts.has(seg)) shifts.set(seg, [gauss(rng), gauss(rng), gauss(rng)].map((v) => v * segShift / Math.sqrt(3)));
    const s = shifts.get(seg);
    const side = !BACKBONE.has(a.name);
    if (side && rng() < (opts.dropSide != null ? opts.dropSide : 0.4)) continue;
    const nz = side ? noise * 2 : noise;
    out.push({ ...a, x: a.x + s[0] + nz * gauss(rng) / Math.sqrt(3), y: a.y + s[1] + nz * gauss(rng) / Math.sqrt(3), z: a.z + s[2] + nz * gauss(rng) / Math.sqrt(3) });
  }
  return out;
}

function transformAtoms(atoms, R, T) {
  return atoms.map((a) => { const v = M3.vec(R, [a.x, a.y, a.z]); return { ...a, x: v[0] + T[0], y: v[1] + T[1], z: v[2] + T[2] }; });
}

function enumerateAsu(cell, ops, dmin) {
  const sym = symmetryInfo(ops.map((s) => (typeof s === 'string' ? parseSymop(s) : s)), cell);
  const MT = M3.T(cell.M);
  const hmax = cell.params.slice(0, 3).map((L) => Math.ceil(L / dmin) + 1);
  const s2max = 1 / (dmin * dmin);
  const out = [];
  const key = (h) => h[0] * 1e6 + h[1] * 1e3 + h[2];
  for (let h = -hmax[0]; h <= hmax[0]; h++) for (let k = -hmax[1]; k <= hmax[1]; k++) for (let l = -hmax[2]; l <= hmax[2]; l++) {
    if (!h && !k && !l) continue;
    const q = M3.vec(MT, [h, k, l]);
    if (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] > s2max) continue;
    // representante canônico: maior chave entre os equivalentes (incluindo Friedel)
    let best = -Infinity;
    for (const op of sym.uniq) {
      const S = op.R;
      const e = [S[0] * h + S[3] * k + S[6] * l, S[1] * h + S[4] * k + S[7] * l, S[2] * h + S[5] * k + S[8] * l].map(Math.round);
      best = Math.max(best, key(e), key(e.map((v) => -v)));
    }
    if (best === key([h, k, l])) out.push([h, k, l]);
  }
  return out;
}

function simulateData({ cellParams, ops, spgName, atomsList, dmin, B = 30, noise = 0.08, seed = 11 }) {
  const cell = makeCell(cellParams);
  const sops = ops.map(parseSymop);
  const rng = mulberry32(seed);
  const hkls = enumerateAsu(cell, sops, dmin);
  const MT = M3.T(cell.M);
  const frac = [];
  for (const atoms of atomsList) for (const a of atoms) {
    const f = M3.vec(cell.M, [a.x, a.y, a.z]);
    frac.push([f[0], f[1], f[2], ELEMENT_Z[a.element] || 6]);
  }
  const symAtoms = [];
  for (const op of sops) for (const f of frac) {
    const v = M3.vec(op.R, f);
    symAtoms.push(v[0] + op.t[0], v[1] + op.t[1], v[2] + op.t[2], f[3]);
  }
  const nA = symAtoms.length / 4;
  const H = [], K = [], L = [], Fo = [], Sg = [];
  for (const h of hkls) {
    const q = M3.vec(MT, h);
    const s2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
    // fator de espalhamento aproximado: Z·exp(-(B+form)s²/4) com "forma" ~ 10 Å²
    const fs = Math.exp(-(B + 10) * s2 / 4);
    let re = 0, im = 0;
    for (let i = 0; i < nA; i++) {
      const ph = TAU * (h[0] * symAtoms[i * 4] + h[1] * symAtoms[i * 4 + 1] + h[2] * symAtoms[i * 4 + 2]);
      re += symAtoms[i * 4 + 3] * Math.cos(ph); im += symAtoms[i * 4 + 3] * Math.sin(ph);
    }
    let I = (re * re + im * im) * fs * fs;
    if (I < 1e-6) continue; // ausências sistemáticas
    const sig = noise * I + 0.02 * Math.sqrt(I) + 1;
    I = Math.max(0, I + sig * gauss(rng));
    H.push(h[0]); K.push(h[1]); L.push(h[2]);
    Fo.push(Math.sqrt(I)); Sg.push(sig / (2 * Math.sqrt(I) + 1e-3));
  }
  return writeMTZ({
    cell: cellParams, symops: ops, spgName, spgNumber: 0, title: 'Sextant MR demo',
    columns: [
      { label: 'H', type: 'H', data: Float32Array.from(H) }, { label: 'K', type: 'H', data: Float32Array.from(K) },
      { label: 'L', type: 'H', data: Float32Array.from(L) }, { label: 'FP', type: 'F', data: Float32Array.from(Fo) },
      { label: 'SIGFP', type: 'Q', data: Float32Array.from(Sg) },
    ],
  });
}

const SPACEGROUPS = {
  'P 21 21 21': ['X,Y,Z', '-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'X+1/2,-Y+1/2,-Z'],
  'P 1 21 1': ['X,Y,Z', '-X,Y+1/2,-Z'],
  'P 31 2 1': ['X,Y,Z', '-Y,X-Y,Z+1/3', '-X+Y,-X,Z+2/3', 'Y,X,-Z', 'X-Y,-Y,-Z+2/3', '-X,-X+Y,-Z+1/3'],
  'C 1 2 1': ['X,Y,Z', '-X,Y,-Z', 'X+1/2,Y+1/2,Z', '-X+1/2,Y+1/2,-Z'],
};

function pdbText(atoms, cellParams, spg) {
  const model = { atoms, xyzw: new Float32Array(atoms.length * 4) };
  atoms.forEach((a, i) => model.xyzw.set([a.x, a.y, a.z, 1], i * 4));
  const pdb = writePDB(model, [{ q: [1, 0, 0, 0], t: [0, 0, 0] }], makeCell(cellParams || [1, 1, 1, 90, 90, 90]), spg || 'P 1', ['synthetic search model (Sextant MR demo)'])
    .split('\n').filter((l) => !l.startsWith('CRYST1') && !l.startsWith('SCALE')).join('\n');
  return 'COMPND    MOL_ID: 1;\nCOMPND   2 MOLECULE: SYNTHETIC HELICAL PROTEIN (HOMOLOG);\nCOMPND   3 CHAIN: A;\n' + pdb;
}

// ligand for the demo crystal: two fused six-membered rings with a carboxylate and an amide arm (17 heavy atoms),
// placed in the most buried empty pocket of the synthetic protein
function demoLigand(protein, rng) {
  const tpl = [];
  const hex = (cx, cy) => Array.from({ length: 6 }, (_, i) => [cx + 1.39 * Math.cos(Math.PI / 6 + i * Math.PI / 3), cy + 1.39 * Math.sin(Math.PI / 6 + i * Math.PI / 3), 0]);
  const r1 = hex(0, 0), r2 = hex(2.41, 0);
  r1.forEach((p) => tpl.push(['C', p])); [r2[0], r2[1], r2[4], r2[5]].forEach((p) => tpl.push(['C', p]));
  tpl[2][0] = 'N';
  tpl.push(['C', [-2.6, 0.75, 0]], ['O', [-3.3, 1.8, 0]], ['O', [-3.2, -0.3, 0]]);
  tpl.push(['C', [4.8, 1.4, 0]], ['N', [6.1, 0.8, 0]], ['C', [7.3, 1.6, 0]], ['O', [4.7, 2.6, 0]]);
  const P = protein.map((a) => [a.x, a.y, a.z]);
  const mn = [0, 1, 2].map((d) => Math.min(...P.map((p) => p[d]))), mx = [0, 1, 2].map((d) => Math.max(...P.map((p) => p[d])));
  const cands = [];
  for (let x = mn[0]; x <= mx[0]; x += 1.5) for (let y = mn[1]; y <= mx[1]; y += 1.5) for (let z = mn[2]; z <= mx[2]; z += 1.5) {
    let dmin = 1e9, nb = 0;
    for (const p of P) { const d2 = (p[0] - x) ** 2 + (p[1] - y) ** 2 + (p[2] - z) ** 2; if (d2 < dmin) dmin = d2; if (d2 < 100) nb++; }
    if (dmin > 16) cands.push({ c: [x, y, z], nb });
  }
  cands.sort((a, b) => b.nb - a.nb);
  let best = null;
  for (const cd of cands.slice(0, 60)) for (let t = 0; t < 40; t++) {
    const R = quatToMat(randomQuat(rng));
    const at = tpl.map(([el, q]) => { const v = M3.vec(R, [q[0] - 2.2, q[1] - 0.6, q[2]]); return [el, [v[0] + cd.c[0], v[1] + cd.c[1], v[2] + cd.c[2]]]; });
    let ok = true, nb = 0;
    for (const [, q] of at) for (const p of P) { const d2 = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2; if (d2 < 3.2 * 3.2) { ok = false; break; } if (d2 < 36) nb++; }
    if (ok && (!best || nb > best.nb)) best = { at, nb };
    if (!ok) continue;
  }
  if (!best) return [];
  return best.at.map(([el, q], i) => ({ name: el + (i + 1), resName: 'LIG', chain: 'A', resSeq: 301, x: q[0], y: q[1], z: q[2], element: el, b: 25, occ: 1, het: true, altLoc: ' ', iCode: ' ' }));
}

function makeDemo(seed = 3) {
  // alvo: P 21 21 21, 1 cópia; modelo de busca: homólogo perturbado em orientação/posição arbitrárias
  const rng = mulberry32(seed);
  const truth = syntheticProtein(5);
  const cellParams = [61.3, 72.8, 84.1, 90, 90, 90];
  const R0 = quatToMat(randomQuat(rng));
  const T0 = [0.31 * 61.3, 0.62 * 72.8, 0.17 * 84.1];
  const ligand = demoLigand(truth, mulberry32(77));
  const target = transformAtoms(truth.concat(ligand), R0, T0);
  const mtz = simulateData({ cellParams, ops: SPACEGROUPS['P 21 21 21'], spgName: 'P 21 21 21', atomsList: [target], dmin: 2.8, seed: 21 });
  const homolog = perturbModel(truth, 9, { dropSide: 0.15, deleteLoop: 0 });
  const search = transformAtoms(homolog, quatToMat(randomQuat(rng)), [12, -7, 30]);
  return { mtz, pdb: pdbText(search) };
}

// ------------------------------------------------------------------ sequências: massa, identidade
const AA3 = { ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G', HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', MSE: 'M', PHE: 'F', PRO: 'P', SER: 'S', THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V', SEC: 'U', PYL: 'O' };
const AA_MASS = { A: 71.0788, R: 156.1875, N: 114.1038, D: 115.0886, C: 103.1388, E: 129.1155, Q: 128.1307, G: 57.0519, H: 137.1411, I: 113.1594, L: 113.1594, K: 128.1741, M: 131.1926, F: 147.1766, P: 97.1167, S: 87.0782, T: 101.1051, W: 186.2132, Y: 163.176, V: 99.1326, U: 150.0388, O: 237.3018 };
function parseSequences(text) { // FASTA (one or more records) or a bare sequence; returns [{name, seq}]
  const out = []; let cur = null;
  for (const raw of String(text).split(/\r?\n/)) {
    const line = raw.trim(); if (!line || line.startsWith(';')) continue;
    if (line.startsWith('>')) { cur = { name: line.slice(1).trim() || 'sequence ' + (out.length + 1), seq: '' }; out.push(cur); continue; }
    if (!cur) { cur = { name: 'sequence', seq: '' }; out.push(cur); }
    cur.seq += line.toUpperCase().replace(/[^A-Z]/g, '');
  }
  return out.filter((r) => r.seq.length);
}
function looksLikeNucleotide(seq) { const n = (seq.match(/[ACGTUN]/g) || []).length; return seq.length > 20 && n / seq.length > 0.9; }
function proteinMass(seq) { let m = 18.015; for (const c of seq) m += AA_MASS[c] || 110; return m; }
function modelChainSequences(atoms, chains) { // one-letter sequence per chain from residues with CA
  const by = new Map(), seen = new Set();
  for (const a of atoms) {
    if (chains && !chains.includes(a.chain)) continue;
    if (a.name !== 'CA' || (a.het && a.resName !== 'MSE')) continue;
    const key = a.chain + '|' + a.resSeq + '|' + (a.iCode || ' ');
    if (seen.has(key)) continue; seen.add(key);
    if (!by.has(a.chain)) by.set(a.chain, '');
    by.set(a.chain, by.get(a.chain) + (AA3[a.resName] || 'X'));
  }
  return Array.from(by, ([chain, seq]) => ({ chain, seq }));
}
const B62_ORDER = 'ARNDCQEGHILKMFPSTWYVBZX';
const B62 = [
  [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, -2, -1, 0], [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1, 0, -1],
  [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 3, 0, -1], [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 4, 1, -1],
  [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2], [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0, 3, -1],
  [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1], [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1, -2, -1],
  [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0, 0, -1], [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -3, -3, -1],
  [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -4, -3, -1], [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0, 1, -1],
  [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -3, -1, -1], [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -3, -3, -1],
  [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2, -1, -2], [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0, 0, 0],
  [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, -1, -1, 0], [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -4, -3, -2],
  [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -3, -2, -1], [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -3, -2, -1],
  [-2, -1, 3, 4, -3, 0, 1, -1, 0, -3, -4, 0, -3, -3, -2, 0, -1, -4, -3, -3, 4, 1, -1], [-1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1],
  [0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0, 0, -2, -1, -1, -1, -1, -1],
];
const B62_IDX = (() => { const m = new Int8Array(128).fill(22); for (let i = 0; i < B62_ORDER.length; i++) m[B62_ORDER.charCodeAt(i)] = i; return m; })();
// Semi-global alignment (end gaps free) with affine gaps (Gotoh), BLOSUM62; open 11, extend 1
function alignSequences(a, b) {
  const n = a.length, m = b.length, GO = 11, GE = 1, NEG = -1e9;
  const ai = Uint8Array.from(a, (c) => B62_IDX[c.charCodeAt(0) & 127]), bi = Uint8Array.from(b, (c) => B62_IDX[c.charCodeAt(0) & 127]);
  const W = m + 1;
  const H = new Float32Array((n + 1) * W), E = new Float32Array((n + 1) * W), F = new Float32Array((n + 1) * W);
  const TB = new Uint8Array((n + 1) * W); // 0 diag, 1 up (gap in b), 2 left (gap in a); bits 2,3: E/F continue flags
  for (let j = 0; j <= m; j++) { H[j] = 0; E[j] = NEG; F[j] = NEG; TB[j] = 2; }
  for (let i = 1; i <= n; i++) {
    H[i * W] = 0; E[i * W] = NEG; F[i * W] = NEG; TB[i * W] = 1;
    for (let j = 1; j <= m; j++) {
      const k = i * W + j;
      const eOpen = H[k - W] - GO, eExt = E[k - W] - GE; E[k] = Math.max(eOpen, eExt);
      const fOpen = H[k - 1] - GO, fExt = F[k - 1] - GE; F[k] = Math.max(fOpen, fExt);
      const d = H[k - W - 1] + B62[ai[i - 1]][bi[j - 1]];
      let best = d, t = 0;
      if (E[k] > best) { best = E[k]; t = 1; }
      if (F[k] > best) { best = F[k]; t = 2; }
      H[k] = best; TB[k] = t | (eExt >= eOpen ? 4 : 0) | (fExt >= fOpen ? 8 : 0);
    }
  }
  // free end gaps: best cell on the last row or column
  let bi_ = n, bj = m, bs = H[n * W + m];
  for (let j = 0; j <= m; j++) if (H[n * W + j] > bs) { bs = H[n * W + j]; bi_ = n; bj = j; }
  for (let i = 0; i <= n; i++) if (H[i * W + m] > bs) { bs = H[i * W + m]; bi_ = i; bj = m; }
  let i = bi_, j = bj, state = 0, ident = 0, aligned = 0, alnA = '', alnB = '';
  for (let x = n; x > i; x--) { alnA = a[x - 1] + alnA; alnB = '-' + alnB; }
  for (let y = m; y > j; y--) { alnA = '-' + alnA; alnB = b[y - 1] + alnB; }
  while (i > 0 && j > 0) {
    const k = i * W + j;
    if (state === 0) state = TB[k] & 3;
    if (state === 0) { aligned++; if (a[i - 1] === b[j - 1]) ident++; alnA = a[i - 1] + alnA; alnB = b[j - 1] + alnB; i--; j--; }
    else if (state === 1) { const cont = TB[k] & 4; alnA = a[i - 1] + alnA; alnB = '-' + alnB; i--; state = cont ? 1 : 0; }
    else { const cont = TB[k] & 8; alnA = '-' + alnA; alnB = b[j - 1] + alnB; j--; state = cont ? 2 : 0; }
  }
  while (i > 0) { alnA = a[i - 1] + alnA; alnB = '-' + alnB; i--; }
  while (j > 0) { alnA = '-' + alnA; alnB = b[j - 1] + alnB; j--; }
  return { score: bs, identical: ident, aligned, identity: aligned ? ident / aligned : 0, coverageA: n ? aligned / n : 0, coverageB: m ? aligned / m : 0, alnA, alnB };
}
// identity of a (multi-chain) search model to the target sequence(s): each model chain against its best target record
function modelTargetIdentity(atoms, chains, records) {
  const modelSeqs = modelChainSequences(atoms, chains);
  const per = modelSeqs.map((ms) => {
    let best = null;
    records.forEach((r, ri) => { const al = alignSequences(ms.seq, r.seq); if (!best || al.score > best.al.score) best = { al, record: ri }; });
    return { chain: ms.chain, length: ms.seq.length, record: best ? best.record : -1, recordName: best ? records[best.record].name : '', ...(best ? best.al : {}) };
  });
  const ident = per.reduce((s, p) => s + (p.identical || 0), 0), aligned = per.reduce((s, p) => s + (p.aligned || 0), 0);
  const modelLen = per.reduce((s, p) => s + p.length, 0);
  const usedRecords = [...new Set(per.map((p) => p.record).filter((r) => r >= 0))];
  const targetLen = usedRecords.reduce((s, r) => s + records[r].seq.length, 0);
  return { perChain: per, identity: aligned ? ident / aligned : 0, identical: ident, aligned, modelLen, targetLen, coverageModel: modelLen ? aligned / modelLen : 0, coverageTarget: targetLen ? aligned / targetLen : 0, usedRecords };
}

// ------------------------------------------------------------------ MTZ faseado (para refinamento)
// Fatores de espalhamento de Cromer-Mann (International Tables Vol. C): a1..a4, b1..b4, c
const CROMER_MANN = {
  C: [2.31, 1.02, 1.5886, 0.865, 20.8439, 10.2075, 0.5687, 51.6512, 0.2156],
  N: [12.2126, 3.1322, 2.0125, 1.1663, 0.0057, 9.8933, 28.9975, 0.5826, -11.529],
  O: [3.0485, 2.2868, 1.5463, 0.867, 13.2771, 5.7011, 0.3239, 32.9089, 0.2508],
  S: [6.9053, 5.2034, 1.4379, 1.5863, 1.4679, 22.2151, 0.2536, 56.172, 0.8669],
  P: [6.4345, 4.1791, 1.78, 1.4908, 1.9067, 27.157, 0.526, 68.1645, 1.1149],
  SE: [17.0006, 5.8196, 3.9731, 4.3543, 2.4098, 0.2726, 15.2372, 43.8163, 2.8409],
};
function formFactor(el, s2) { // s2 = 1/d²
  const c = CROMER_MANN[el] || CROMER_MANN.C;
  const x = s2 / 4;
  let f = c[8];
  for (let i = 0; i < 4; i++) f += c[i] * Math.exp(-c[i + 4] * x);
  if (!CROMER_MANN[el]) f *= (ELEMENT_Z[el] || 6) / 6;
  return f;
}
function besselRatio(x) { // I1(x)/I0(x)
  if (x < 1e-6) return x / 2;
  if (x < 3.75) {
    const t = (x / 3.75) ** 2;
    const i0 = 1 + t * (3.5156229 + t * (3.0899424 + t * (1.2067492 + t * (0.2659732 + t * (0.0360768 + t * 0.0045813)))));
    const i1 = x * (0.5 + t * (0.87890594 + t * (0.51498869 + t * (0.15084934 + t * (0.02658733 + t * (0.00301532 + t * 0.00032411))))));
    return i1 / i0;
  }
  const u = 3.75 / x;
  const i0 = 0.39894228 + u * (0.01328592 + u * (0.00225319 + u * (-0.00157565 + u * (0.00916281 + u * (-0.02057706 + u * (0.02635537 + u * (-0.01647633 + u * 0.00392377)))))));
  const i1 = 0.39894228 + u * (-0.03988024 + u * (-0.00362018 + u * (0.00163801 + u * (-0.01031555 + u * (0.02282967 + u * (-0.02895312 + u * (0.01787654 - u * 0.00420059)))))));
  return i1 / i0;
}
function hashFlag(h, k, l, n) { // conjunto livre determinístico
  let x = (h * 73856093) ^ (k * 19349663) ^ (l * 83492791);
  x = Math.imul(x ^ (x >>> 16), 0x45d9f3b); x = Math.imul(x ^ (x >>> 16), 0x45d9f3b); x ^= x >>> 16;
  return (x >>> 0) % n;
}

function wrap360(x) { let v = x % 360; if (v < 0) v += 360; v = Math.fround(v); return v >= 360 ? 0 : v; }
async function phasedMTZ(mtz, choice, model, poses, backend, progress = async () => {}) {
  const cell = makeCell(mtz.cell);
  const ops = mtz.symops;
  const nc = mtz.ncol, n = mtz.nref, D = mtz.data;
  const ih = mtz.columns.findIndex((c) => c.type === 'H');
  const MT = M3.T(cell.M);
  // reflexões: h, k, l, s²; ε, cêntricas e ausências sistemáticas
  const hs = new Float32Array(n * 4), eps = new Float32Array(n), centric = new Uint8Array(n), absent = new Uint8Array(n);
  for (let r = 0; r < n; r++) {
    const h = [Math.round(D[r * nc + ih]), Math.round(D[r * nc + ih + 1]), Math.round(D[r * nc + ih + 2])];
    const q = M3.vec(MT, h);
    hs.set([h[0], h[1], h[2], q[0] * q[0] + q[1] * q[1] + q[2] * q[2]], r * 4);
    let e = 0;
    for (const op of ops) {
      const S = op.R;
      const sh = [S[0] * h[0] + S[3] * h[1] + S[6] * h[2], S[1] * h[0] + S[4] * h[1] + S[7] * h[2], S[2] * h[0] + S[5] * h[1] + S[8] * h[2]];
      if (sh[0] === h[0] && sh[1] === h[1] && sh[2] === h[2]) {
        e++;
        const b = h[0] * op.t[0] + h[1] * op.t[1] + h[2] * op.t[2];
        if (Math.abs(b - Math.round(b)) > 1e-3) absent[r] = 1;
      }
      if (sh[0] === -h[0] && sh[1] === -h[1] && sh[2] === -h[2]) centric[r] = 1;
    }
    eps[r] = e || 1;
  }
  // átomos do modelo posicionado, expandidos para P1 (coordenadas fracionárias, B)
  const elements = [], elIndex = new Map();
  const atomEl = model.atoms.map((a) => { const e = a.element in CROMER_MANN || ELEMENT_Z[a.element] ? a.element : 'C'; if (!elIndex.has(e)) { elIndex.set(e, elements.length); elements.push(e); } return elIndex.get(e); });
  const na = model.natoms * poses.length * ops.length;
  const atoms = new Float32Array(na * 4), el = new Uint32Array(na);
  let ai = 0;
  for (const pose of poses) {
    const f = poseCartesian(model, pose, cell);
    for (let i = 0; i < model.natoms; i++) {
      const c = f(model.xyzw[i * 4], model.xyzw[i * 4 + 1], model.xyzw[i * 4 + 2]);
      const x = M3.vec(cell.M, c);
      const B = Math.min(150, Math.max(5, model.atoms[i].b || 30));
      for (const op of ops) {
        const S = op.R;
        const y = [S[0] * x[0] + S[1] * x[1] + S[2] * x[2] + op.t[0], S[3] * x[0] + S[4] * x[1] + S[5] * x[2] + op.t[1], S[6] * x[0] + S[7] * x[1] + S[8] * x[2] + op.t[2]];
        atoms.set([y[0] - Math.floor(y[0]), y[1] - Math.floor(y[1]), y[2] - Math.floor(y[2]), B], ai * 4);
        el[ai] = atomEl[i]; ai++;
      }
    }
  }
  const nel = elements.length;
  const fe = new Float32Array(n * nel);
  for (let r = 0; r < n; r++) for (let e = 0; e < nel; e++) fe[r * nel + e] = formFactor(elements[e], hs[r * 4 + 3]);
  const Fc = await backend.fcalc(hs, atoms, el, fe, nel, (f) => progress(0.9 * f));

  // observações
  const Fo = new Float32Array(n).fill(NaN), sigFo = new Float32Array(n).fill(NaN);
  for (let r = 0; r < n; r++) {
    const v = D[r * nc + choice.index];
    if (!isFinite(v) || absent[r] || hs[r * 4 + 3] === 0) continue;
    const sg = choice.sigIndex >= 0 ? D[r * nc + choice.sigIndex] : NaN;
    if (choice.intensity) { const F = Math.sqrt(Math.max(v, 0)); Fo[r] = F; sigFo[r] = isFinite(sg) ? (F > 1e-3 ? sg / (2 * F) : Math.sqrt(Math.abs(sg))) : NaN; }
    else { Fo[r] = v; sigFo[r] = sg; }
  }
  // conjunto R-free: usa o da entrada se houver
  let freeCol = mtz.columns.findIndex((c) => c.type === 'I' && /free/i.test(c.label));
  let freeFlag = new Float32Array(n), freeVal;
  if (freeCol >= 0) {
    let mx = 0; for (let r = 0; r < n; r++) { const v = D[r * nc + freeCol]; freeFlag[r] = v; if (isFinite(v)) mx = Math.max(mx, v); }
    freeVal = mx <= 1 ? 1 : 0;
  } else {
    for (let r = 0; r < n; r++) freeFlag[r] = hashFlag(hs[r * 4], hs[r * 4 + 1], hs[r * 4 + 2], 20);
    freeVal = 0;
  }
  const isFree = (r) => freeFlag[r] === freeVal;

  // escala global k·exp(-B s²/4) por regressão em bins
  const obs = [];
  for (let r = 0; r < n; r++) if (isFinite(Fo[r]) && !isFree(r)) obs.push(r);
  if (obs.length < 50) throw new Error('Too few observed reflections to scale the model.');
  obs.sort((a, b) => hs[a * 4 + 3] - hs[b * 4 + 3]);
  const nb = Math.max(6, Math.min(30, Math.floor(obs.length / 250)));
  const edges = []; for (let b = 1; b < nb; b++) edges.push(hs[obs[Math.floor(b * obs.length / nb)] * 4 + 3]);
  const binOf = (s2) => { let lo = 0, hi = edges.length; while (lo < hi) { const m = (lo + hi) >> 1; if (s2 < edges[m]) hi = m; else lo = m + 1; } return lo; };
  const Fc2 = (r) => Fc[2 * r] * Fc[2 * r] + Fc[2 * r + 1] * Fc[2 * r + 1];
  const bs = Array.from({ length: nb }, () => ({ so: 0, sc: 0, ss: 0, n: 0 }));
  for (const r of obs) { const b = bs[binOf(hs[r * 4 + 3])]; b.so += Fo[r] * Fo[r] / eps[r]; b.sc += Fc2(r) / eps[r]; b.ss += hs[r * 4 + 3]; b.n++; }
  let sx = 0, sy = 0, sxx = 0, sxy = 0, m = 0;
  for (const b of bs) if (b.n && b.sc > 0 && b.so > 0) { const x = b.ss / b.n, y = Math.log(b.so / b.sc); sx += x; sy += y; sxx += x * x; sxy += x * y; m++; }
  const slope = (m * sxy - sx * sy) / Math.max(1e-12, m * sxx - sx * sx), icpt = (sy - slope * sx) / m;
  const kScale = Math.exp(icpt / 2), Bscale = -2 * slope; // Fo ≈ k·exp(-B s²/4)·|Fc|
  const scale = (r) => kScale * Math.exp(-0.25 * Bscale * hs[r * 4 + 3]);
  // σA por bin (a partir de E normalizados), suavizado
  const st = Array.from({ length: nb }, () => ({ so: 0, sc: 0, n: 0, e22: 0, na: 0 }));
  for (const r of obs) { const b = st[binOf(hs[r * 4 + 3])]; const fc2 = Fc2(r) * scale(r) ** 2; b.so += Fo[r] * Fo[r] / eps[r]; b.sc += fc2 / eps[r]; b.n++; }
  for (const r of obs) {
    if (centric[r]) continue;
    const b = st[binOf(hs[r * 4 + 3])]; const fc2 = Fc2(r) * scale(r) ** 2;
    b.e22 += (Fo[r] * Fo[r] / eps[r] / (b.so / b.n)) * (fc2 / eps[r] / (b.sc / b.n)); b.na++;
  }
  const sa = st.map((b) => (b.na > 10 ? Math.sqrt(Math.min(0.95 ** 2, Math.max(0.05 ** 2, b.e22 / b.na - 1))) : NaN));
  for (let i = 0; i < nb; i++) if (!isFinite(sa[i])) sa[i] = 0.3;
  const saS = sa.map((v, i) => (sa[Math.max(0, i - 1)] + v + sa[Math.min(nb - 1, i + 1)]) / 3);

  // coeficientes de mapa
  const out = { FC: new Float32Array(n), PHIC: new Float32Array(n), FWT: new Float32Array(n), PHWT: new Float32Array(n), DELFWT: new Float32Array(n), PHDELWT: new Float32Array(n), FOM: new Float32Array(n).fill(NaN) };
  let rw = [0, 0], rf = [0, 0], fomSum = 0, fomN = 0, nWork = 0, nFree = 0, s2lo = Infinity, s2hi = 0;
  for (let r = 0; r < n; r++) {
    const k = scale(r), fr = Fc[2 * r] * k, fi = Fc[2 * r + 1] * k;
    const fcA = absent[r] ? 0 : Math.hypot(fr, fi);
    const phi = Math.atan2(fi, fr) / D2R;
    out.FC[r] = fcA; out.PHIC[r] = wrap360(phi);
    const b = st[binOf(hs[r * 4 + 3])], bi = binOf(hs[r * 4 + 3]);
    const sA = saS[bi], Dw = b.n ? sA * Math.sqrt(b.so / b.sc) : 0;
    let fwt, dfwt;
    if (!isFinite(Fo[r])) { fwt = Dw * fcA; dfwt = 0; }
    else {
      const eo = Fo[r] / Math.sqrt(eps[r] * b.so / b.n), ec = fcA / Math.sqrt(eps[r] * b.sc / b.n);
      const X = 2 * sA * eo * ec / (1 - sA * sA);
      const mfom = centric[r] ? Math.tanh(X / 2) : besselRatio(X);
      out.FOM[r] = mfom; fomSum += mfom; fomN++;
      fwt = centric[r] ? mfom * Fo[r] : 2 * mfom * Fo[r] - Dw * fcA;
      dfwt = mfom * Fo[r] - Dw * fcA;
      const acc = isFree(r) ? rf : rw; acc[0] += Math.abs(Fo[r] - fcA); acc[1] += Fo[r];
      if (isFree(r)) nFree++; else nWork++;
      const s2 = hs[r * 4 + 3]; if (s2 < s2lo) s2lo = s2; if (s2 > s2hi) s2hi = s2;
    }
    const sign = (v, ph) => (v < 0 ? [-v, wrap360(ph + 180)] : [v, ph]);
    [out.FWT[r], out.PHWT[r]] = sign(fwt, out.PHIC[r]);
    [out.DELFWT[r], out.PHDELWT[r]] = sign(dfwt, out.PHIC[r]);
  }
  await progress(0.95);

  // colunas: originais (H K L primeiro), F/SIGF se a entrada só tiver intensidades, R-free e as novas
  const cols = [];
  const used = new Set();
  const col = (j) => { const a = new Float32Array(n); for (let r = 0; r < n; r++) a[r] = D[r * nc + j]; return a; };
  // Map coefficients and phases left over from earlier programs (2FOFCWT/PH2FOFCWT, FWT/PHWT, FC/PHIC, HL, FOM...)
  // come from a different model: drop them so only this solution's maps are in the file. Observations,
  // sigmas, R-free flags and anomalous data are kept.
  const keepAlways = new Set([choice.index, choice.sigIndex, freeCol]);
  const drop = new Set();
  mtz.columns.forEach((c, j) => {
    if (keepAlways.has(j)) return;
    if (c.type === 'P' || c.type === 'A' || c.type === 'W') {
      drop.add(j);
      if (c.type === 'P' && j > 0 && mtz.columns[j - 1].type === 'F' && !keepAlways.has(j - 1)) drop.add(j - 1);
    }
  });
  const dropped = Array.from(drop).sort((x, y) => x - y).map((j) => mtz.columns[j].label);
  const order = [ih, ih + 1, ih + 2].concat(mtz.columns.map((_, j) => j).filter((j) => (j < ih || j > ih + 2) && !drop.has(j)));
  for (const j of order) { const c = mtz.columns[j]; cols.push({ label: c.label, type: c.type, data: col(j) }); used.add(c.label.toUpperCase()); }
  const uniq = (lab) => { let l = lab; for (let i = 2; used.has(l.toUpperCase()); i++) l = lab + '_' + i; used.add(l.toUpperCase()); return l; };
  const added = [];
  const add = (label, type, data) => { const l = uniq(label); cols.push({ label: l, type, data }); added.push(l); return l; };
  let fLabels = null;
  if (choice.intensity && !mtz.columns.some((c) => c.type === 'F')) fLabels = [add('FP', 'F', Fo), add('SIGFP', 'Q', sigFo)];
  let freeLabel = freeCol >= 0 ? mtz.columns[freeCol].label : add('FreeR_flag', 'I', freeFlag);
  add('FC', 'F', out.FC); add('PHIC', 'P', out.PHIC);
  add('FWT', 'F', out.FWT); add('PHWT', 'P', out.PHWT);
  add('DELFWT', 'F', out.DELFWT); add('PHDELWT', 'P', out.PHDELWT);
  add('FOM', 'W', out.FOM);
  const buffer = writeMTZ({ cell: mtz.cell, symops: ops, spgName: mtz.spgName || 'P 1', spgNumber: mtz.spgNumber, syminf: mtz.syminf, columns: cols, wavelength: mtz.wavelength, title: 'Sextant MR beta ' + MR_VERSION + ' phased data' });
  await progress(1);
  return {
    buffer,
    stats: {
      rwork: rw[1] ? rw[0] / rw[1] : NaN, rfree: rf[1] ? rf[0] / rf[1] : NaN, fom: fomN ? fomSum / fomN : NaN,
      k: kScale, B: Bscale, sigmaA: saS, nref: n, nobs: fomN, added, freeLabel, freeGenerated: freeCol < 0, freeVal, fLabels,
      natomsP1: na, dropped, nWork, nFree, binRanges: Array.from({ length: nb }, (_, i) => [i === 0 ? 1 / Math.sqrt(hs[obs[0] * 4 + 3]) : 1 / Math.sqrt(edges[i - 1]), i === nb - 1 ? 1 / Math.sqrt(hs[obs[obs.length - 1] * 4 + 3]) : 1 / Math.sqrt(edges[i])]), binCounts: st.map((b) => b.n), dmax: 1 / Math.sqrt(s2lo), dmin: 1 / Math.sqrt(s2hi),
    },
  };
}

const MR = {
  version: MR_VERSION, M3, quatToMat, matToQuat, rotAngle, axisRot, matToEulerZYZ, randomQuat, mulberry32, gauss,
  makeCell, parseSymop, symmetryInfo, parseMTZ, mtzColumnChoices, mtzToData, writeMTZ,
  parsePDB, parseCIF, parseCoordinates, prepareModel, writePDB, chothiaLeskRms, prepareReflections,
  ccOfF, superFibonacciRotations, rotationsForStep, packQuats, gridSpec, CPUBackend, createGPUBackend,
  stats, poseF, fixedF, searchBox, pickRotationPeaks, pickTranslationPeaks, packingClash, refinePose, nearestEquivalent,
  matthews, runMR, syntheticProtein, demoLigand, perturbModel, transformAtoms, enumerateAsu, simulateData, SPACEGROUPS, makeDemo, pdbText,
  phasedMTZ, pdbToMmcif, formFactor, besselRatio, parseSequences, looksLikeNucleotide, proteinMass, modelChainSequences, alignSequences, modelTargetIdentity, chainSummary, chainMapping, modelChains,
  WGSL: { WGSL_GRID, WGSL_ROT, WGSL_SF, WGSL_TF, WGSL_POSE, WGSL_FC },
};
if (typeof module !== 'undefined' && module.exports) module.exports = MR;
root.MR = MR;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* FFT (mixed radix) shared with the Echo Density Viewer / Sextant MR. */
(function (root) {
  'use strict';
  function factorize(n) {
    var f = [], m = n;
    while (m % 4 === 0) { f.push(4); m /= 4; }
    while (m % 2 === 0) { f.push(2); m /= 2; }
    for (var p = 3; p * p <= m; p += 2) while (m % p === 0) { f.push(p); m /= p; }
    if (m > 1) f.push(m);
    return f;
  }
  function FFT(n) {
    this.n = n; this.f = factorize(n);
    this.c = new Float64Array(n); this.s = new Float64Array(n);
    for (var k = 0; k < n; k++) { var a = -2 * Math.PI * k / n; this.c[k] = Math.cos(a); this.s[k] = Math.sin(a); }
    this.iR = new Float64Array(n); this.iI = new Float64Array(n);
    var pmax = Math.max.apply(null, this.f.concat([1]));
    this.tr = new Float64Array(pmax); this.ti = new Float64Array(pmax);
  }
  // in-place forward transform (exp(-2 pi i jk/n)) of Float64Array re, im
  FFT.prototype.run = function (re, im) {
    var n = this.n;
    if (n === 1) return;
    this.iR.set(re); this.iI.set(im);
    this.oR = re; this.oI = im;
    this.rec(0, 1, 0, n, 0);
  };
  FFT.prototype.rec = function (inOff, stride, outOff, len, fi) {
    var oR = this.oR, oI = this.oI;
    if (len === 1) { oR[outOff] = this.iR[inOff]; oI[outOff] = this.iI[inOff]; return; }
    var p = this.f[fi], m = len / p, q, r, k;
    for (q = 0; q < p; q++) this.rec(inOff + q * stride, stride * p, outOff + q * m, m, fi + 1);
    var n = this.n, C = this.c, S = this.s, tr = this.tr, ti = this.ti, tw = n / len, np = n / p;
    if (p === 2) {
      for (k = 0; k < m; k++) {
        var a = outOff + k, b = a + m, w = k * tw;
        var br = oR[b] * C[w] - oI[b] * S[w], bi = oR[b] * S[w] + oI[b] * C[w];
        var ar = oR[a], ai = oI[a];
        oR[a] = ar + br; oI[a] = ai + bi; oR[b] = ar - br; oI[b] = ai - bi;
      }
      return;
    }
    if (p === 4) {
      for (k = 0; k < m; k++) {
        var i0 = outOff + k, i1 = i0 + m, i2 = i1 + m, i3 = i2 + m;
        var w1 = k * tw, w2 = 2 * k * tw, w3 = 3 * k * tw;
        var x0r = oR[i0], x0i = oI[i0];
        var x1r = oR[i1] * C[w1] - oI[i1] * S[w1], x1i = oR[i1] * S[w1] + oI[i1] * C[w1];
        var x2r = oR[i2] * C[w2] - oI[i2] * S[w2], x2i = oR[i2] * S[w2] + oI[i2] * C[w2];
        var x3r = oR[i3] * C[w3] - oI[i3] * S[w3], x3i = oR[i3] * S[w3] + oI[i3] * C[w3];
        var t0r = x0r + x2r, t0i = x0i + x2i, t1r = x0r - x2r, t1i = x0i - x2i;
        var t2r = x1r + x3r, t2i = x1i + x3i, t3r = x1r - x3r, t3i = x1i - x3i;
        // forward: multiply t3 by -i
        oR[i0] = t0r + t2r; oI[i0] = t0i + t2i;
        oR[i2] = t0r - t2r; oI[i2] = t0i - t2i;
        oR[i1] = t1r + t3i; oI[i1] = t1i - t3r;
        oR[i3] = t1r - t3i; oI[i3] = t1i + t3r;
      }
      return;
    }
    for (k = 0; k < m; k++) {
      for (q = 0; q < p; q++) {
        var idx = outOff + q * m + k, ww = (q * k * tw) % n;
        tr[q] = oR[idx] * C[ww] - oI[idx] * S[ww]; ti[q] = oR[idx] * S[ww] + oI[idx] * C[ww];
      }
      for (r = 0; r < p; r++) {
        var sr = 0, si = 0;
        for (q = 0; q < p; q++) { var w3b = (q * r * np) % n; sr += tr[q] * C[w3b] - ti[q] * S[w3b]; si += tr[q] * S[w3b] + ti[q] * C[w3b]; }
        oR[outOff + k + r * m] = sr; oI[outOff + k + r * m] = si;
      }
    }
  };

  function niceSize(n) {
    n = Math.max(2, Math.ceil(n));
    for (;;) {
      if (n % 2 === 0) {
        var m = n;
        while (m % 2 === 0) m /= 2; while (m % 3 === 0) m /= 3; while (m % 5 === 0) m /= 5;
        if (m === 1) return n;
      }
      n++;
    }
  }

  function fft3d(re, im, N, progress) {
    var nx = N[0], ny = N[1], nz = N[2], axes = [nx, ny, nz];
    for (var ax = 0; ax < 3; ax++) {
      var len = axes[ax], fft = new FFT(len), lr = new Float64Array(len), li = new Float64Array(len);
      var stride = ax === 0 ? 1 : ax === 1 ? nx : nx * ny;
      var o1 = ax === 0 ? ny : nx, o2 = ax === 2 ? ny : nz; // the two other axes
      for (var b = 0; b < o2; b++) {
        for (var a = 0; a < o1; a++) {
          var base;
          if (ax === 0) base = nx * (a + ny * b);
          else if (ax === 1) base = a + nx * ny * b;
          else base = a + nx * b;
          for (var t = 0, p = base; t < len; t++, p += stride) { lr[t] = re[p]; li[t] = im[p]; }
          fft.run(lr, li);
          for (t = 0, p = base; t < len; t++, p += stride) { re[p] = lr[t]; im[p] = li[t]; }
        }
        if (progress && (b & 7) === 0) progress((ax + b / o2) / 3);
      }
    }
  }

  /* Map synthesis. opts: {h,k,l: Int32Array, F, phi(deg): Float32Array, cell:[6], symops:[{R,t}], rate, maxPoints}
     returns {data: Float32Array (x fastest), N:[3]} with rho(x) = sum_h F(h) exp(i phi) exp(-2 pi i h.x) */
  function synthesize(opts, progress) {
    var H = opts.h, K = opts.k, L = opts.l, F = opts.F, P = opts.phi, nref = H.length, ops = opts.symops;
    var hmax = [0, 0, 0];
    var i, j;
    for (i = 0; i < nref; i++) {
      if (!(F[i] === F[i]) || !(P[i] === P[i])) continue;
      // expanded indices bounded by max |h|,|k|,|l| over symmetry mates
      for (j = 0; j < ops.length; j++) {
        var R = ops[j].R;
        var h2 = H[i] * R[0] + K[i] * R[3] + L[i] * R[6], k2 = H[i] * R[1] + K[i] * R[4] + L[i] * R[7], l2 = H[i] * R[2] + K[i] * R[5] + L[i] * R[8];
        if (Math.abs(h2) > hmax[0]) hmax[0] = Math.abs(h2);
        if (Math.abs(k2) > hmax[1]) hmax[1] = Math.abs(k2);
        if (Math.abs(l2) > hmax[2]) hmax[2] = Math.abs(l2);
      }
    }
    var dmin = opts.dmin || 2.0, rate = opts.rate || 3, maxPts = opts.maxPoints || 36e6, N;
    for (;;) {
      N = [0, 1, 2].map(function (d) { return niceSize(Math.max(2 * hmax[d] + 1, opts.cell[d] / (dmin / rate))); });
      if (N[0] * N[1] * N[2] <= maxPts || rate <= 2.0) break;
      rate -= 0.25;
    }
    var total = N[0] * N[1] * N[2];
    var re = new Float32Array(total), im = new Float32Array(total);
    var twoPi = 2 * Math.PI, d2r = Math.PI / 180;
    function put(h, k, l, amp, ph) {
      var a = ((h % N[0]) + N[0]) % N[0], b = ((k % N[1]) + N[1]) % N[1], c = ((l % N[2]) + N[2]) % N[2];
      var idx = a + N[0] * (b + N[1] * c);
      re[idx] = amp * Math.cos(ph); im[idx] = amp * Math.sin(ph);
    }
    for (i = 0; i < nref; i++) {
      var f = F[i], ph = P[i];
      if (!(f === f) || !(ph === ph) || f === 0) continue;
      if (H[i] === 0 && K[i] === 0 && L[i] === 0) continue;
      ph *= d2r;
      for (j = 0; j < ops.length; j++) {
        var Rm = ops[j].R, T = ops[j].t;
        var hh = Math.round(H[i] * Rm[0] + K[i] * Rm[3] + L[i] * Rm[6]);
        var kk = Math.round(H[i] * Rm[1] + K[i] * Rm[4] + L[i] * Rm[7]);
        var ll = Math.round(H[i] * Rm[2] + K[i] * Rm[5] + L[i] * Rm[8]);
        var shift = twoPi * (H[i] * T[0] + K[i] * T[1] + L[i] * T[2]);
        var p2 = ph - shift;
        put(hh, kk, ll, f, p2);
        put(-hh, -kk, -ll, f, -p2);
      }
    }
    fft3dF32(re, im, N, progress);
    return { data: re, N: N, rate: rate };
  }
  // Float32 storage wrapper for fft3d (uses Float64 line buffers internally)
  function fft3dF32(re, im, N, progress) { fft3d(re, im, N, progress); }

  root.DVFFT = { FFT: FFT, fft3d: fft3d, synthesize: synthesize, niceSize: niceSize, factorize: factorize };
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));
if (typeof module !== 'undefined' && module.exports) module.exports = globalThis.DVFFT;

/* Sextant Events — pan-dataset density analysis (PanDDA-style) for weak binders. Echo Life Sciences.
 * Runs in Web Workers and on the page; the per-point statistics run on the GPU (WebGPU) with a CPU fallback.
 *
 * Method (after Pearce et al. 2017, PanDDA; and PanDDA 2, Pearce/Skyner/Krojer 2022–24):
 *  1  every data set's 2mFo−DFc map (FWT/PHWT of its own refined apo model) is truncated to the resolution of its shell,
 *     put on the reference's Wilson scale (isotropic B), normalised, and sampled on one Cartesian grid around the
 *     reference protein, after a LOCAL superposition (one transform per reference Cα, from the Cα within 8 Å);
 *  2  for each test data set, the ground state is its K nearest data sets in map-correlation space (PanDDA 2), taken from
 *     the pool of data sets at the same or better resolution (optionally only those named as apo);
 *  3  at every grid point, mean μ and an uncertainty-adjusted spread σ_adj are fitted by maximum likelihood with each
 *     comparator's own map uncertainty σ_i (Q–Q estimate), and the Z-map is z = (ρ − μ) / √(σ_adj² + σ_t²)  [GPU];
 *  4  events: connected clusters of Z above a cut-off with a minimum peak and volume;
 *  5  the background density correction (BDC) is the fraction of the mean map to subtract so that the local
 *     correlation of the event map with the mean map drops furthest below its global value;
 *     event map = (ρ − BDC·μ) / (1 − BDC).  Weak binders show up at high BDC (low 1 − BDC).
 */
(function (root) {
'use strict';
const EV = root.EV || (root.EV = {});
EV.VERSION = '0.2.3.0'; // bump on every change

const WATERS = new Set(['HOH', 'WAT', 'H2O', 'DOD']);

// ------------------------------------------------------------------ models
function parseAtoms(text) {
  const atoms = [];
  for (const l of text.split('\n')) {
    if (!(l.startsWith('ATOM  ') || l.startsWith('HETATM'))) continue;
    const alt = l[16]; if (alt !== ' ' && alt !== 'A') continue;
    const resName = l.slice(17, 20).trim();
    const el = (l.slice(76, 78).trim() || l.slice(12, 14).trim().replace(/[0-9]/g, '')).toUpperCase();
    if (el === 'H' || el === 'D') continue;
    atoms.push({ het: l.startsWith('HETATM'), name: l.slice(12, 16).trim(), resName, chain: l[21], resSeq: parseInt(l.slice(22, 26), 10), p: [+l.slice(30, 38), +l.slice(38, 46), +l.slice(46, 54)], b: +l.slice(60, 66) || 30, el, line: l });
  }
  return atoms;
}
function caList(atoms) { return atoms.filter((a) => !a.het && a.name === 'CA'); }
function pdbHeader(text) {
  const num = (re) => { const m = re.exec(text); return m ? parseFloat(m[1]) : null; };
  const cr = text.split('\n').find((s) => s.startsWith('CRYST1'));
  return {
    rwork: num(/R VALUE\s+\(WORKING SET\)\s*:\s*([0-9.]+)/), rfree: num(/FREE R VALUE\s*:\s*([0-9.]+)/), dmin: num(/RESOLUTION RANGE HIGH \(ANGSTROMS\)\s*:\s*([0-9.]+)/),
    cell: cr ? [+cr.slice(6, 15), +cr.slice(15, 24), +cr.slice(24, 33), +cr.slice(33, 40), +cr.slice(40, 47), +cr.slice(47, 54)] : null, spg: cr ? cr.slice(55, 66).trim() : null,
  };
}

// ------------------------------------------------------------------ superposition (Horn quaternion, Jacobi eigen)
function jacobi4(A) {
  const a = A.map((r) => r.slice()), v = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
  for (let sweep = 0; sweep < 50; sweep++) {
    let off = 0; for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++) off += a[i][j] * a[i][j];
    if (off < 1e-20) break;
    for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) {
      if (Math.abs(a[p][q]) < 1e-30) continue;
      const th = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < 4; k++) { const akp = a[k][p], akq = a[k][q]; a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
      for (let k = 0; k < 4; k++) { const apk = a[p][k], aqk = a[q][k]; a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk; }
      for (let k = 0; k < 4; k++) { const vkp = v[k][p], vkq = v[k][q]; v[k][p] = c * vkp - s * vkq; v[k][q] = s * vkp + c * vkq; }
    }
  }
  return { values: [0, 1, 2, 3].map((i) => a[i][i]), vectors: v };
}
/* R, t with R·P + t ≈ Q (least squares); weights optional */
function superpose(P, Q, W) {
  const n = P.length; let ws = 0; const cp = [0, 0, 0], cq = [0, 0, 0];
  for (let i = 0; i < n; i++) { const w = W ? W[i] : 1; ws += w; for (let k = 0; k < 3; k++) { cp[k] += w * P[i][k]; cq[k] += w * Q[i][k]; } }
  for (let k = 0; k < 3; k++) { cp[k] /= ws; cq[k] /= ws; }
  const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < n; i++) { const w = W ? W[i] : 1; for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) S[a][b] += w * (P[i][a] - cp[a]) * (Q[i][b] - cq[b]); }
  const [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = S;
  const N = [[xx + yy + zz, yz - zy, zx - xz, xy - yx], [yz - zy, xx - yy - zz, xy + yx, zx + xz], [zx - xz, xy + yx, -xx + yy - zz, yz + zy], [xy - yx, zx + xz, yz + zy, -xx - yy + zz]];
  const e = jacobi4(N); let bi = 0; for (let i = 1; i < 4; i++) if (e.values[i] > e.values[bi]) bi = i;
  const [w, x, y, z] = [0, 1, 2, 3].map((k) => e.vectors[k][bi]);
  const R = [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y), 2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x), 2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)];
  const t = [cq[0] - (R[0] * cp[0] + R[1] * cp[1] + R[2] * cp[2]), cq[1] - (R[3] * cp[0] + R[4] * cp[1] + R[5] * cp[2]), cq[2] - (R[6] * cp[0] + R[7] * cp[1] + R[8] * cp[2])];
  let s2 = 0; for (let i = 0; i < n; i++) { const p = P[i], q = Q[i]; const r = [R[0] * p[0] + R[1] * p[1] + R[2] * p[2] + t[0] - q[0], R[3] * p[0] + R[4] * p[1] + R[5] * p[2] + t[1] - q[1], R[6] * p[0] + R[7] * p[1] + R[8] * p[2] + t[2] - q[2]]; s2 += r[0] * r[0] + r[1] * r[1] + r[2] * r[2]; }
  return { R, t, rmsd: Math.sqrt(s2 / Math.max(1, n)), n };
}
const apply = (T, p) => [T.R[0] * p[0] + T.R[1] * p[1] + T.R[2] * p[2] + T.t[0], T.R[3] * p[0] + T.R[4] * p[1] + T.R[5] * p[2] + T.t[1], T.R[6] * p[0] + T.R[7] * p[1] + T.R[8] * p[2] + T.t[2]];
const invert = (T) => { const R = T.R, Rt = [R[0], R[3], R[6], R[1], R[4], R[7], R[2], R[5], R[8]]; const t = [-(Rt[0] * T.t[0] + Rt[1] * T.t[1] + Rt[2] * T.t[2]), -(Rt[3] * T.t[0] + Rt[4] * T.t[1] + Rt[5] * T.t[2]), -(Rt[6] * T.t[0] + Rt[7] * T.t[1] + Rt[8] * T.t[2])]; return { R: Rt, t }; };
/* reference -> data set: one global transform and one local transform per reference Cα (Cα within 8 Å) */
function alignToReference(refCA, dsCA, radius) {
  const key = (a) => a.chain + '|' + a.resSeq;
  const dm = new Map(dsCA.map((a) => [key(a), a.p]));
  const pairs = refCA.map((a, i) => ({ i, p: a.p, q: dm.get(key(a)) })).filter((x) => x.q);
  if (pairs.length < 10) {
    // chains may be named differently: match by residue number only
    const dm2 = new Map(dsCA.map((a) => [a.resSeq + a.resName, a.p]));
    pairs.length = 0; refCA.forEach((a, i) => { const q = dm2.get(a.resSeq + a.resName); if (q) pairs.push({ i, p: a.p, q }); });
  }
  if (pairs.length < 3) throw new Error('fewer than 3 Cα atoms in common with the reference model');
  const global = superpose(pairs.map((x) => x.p), pairs.map((x) => x.q));
  const R2 = (radius || 8) ** 2, local = new Float64Array(refCA.length * 12);
  for (let i = 0; i < refCA.length; i++) {
    const c = refCA[i].p, near = pairs.filter((x) => (x.p[0] - c[0]) ** 2 + (x.p[1] - c[1]) ** 2 + (x.p[2] - c[2]) ** 2 <= R2);
    const T = near.length >= 4 ? superpose(near.map((x) => x.p), near.map((x) => x.q)) : global;
    local.set(T.R, 12 * i); local.set(T.t, 12 * i + 9);
  }
  return { global: { R: global.R, t: global.t }, rmsd: global.rmsd, nPairs: pairs.length, local };
}

// ------------------------------------------------------------------ the reference grid
/* Cartesian grid (spacing h) over the reference protein; points within maskRadius of a protein atom are analysed */
function buildGrid(refText, h, maskRadius) {
  const atoms = parseAtoms(refText).filter((a) => !a.het || !WATERS.has(a.resName)).filter((a) => !a.het);
  const ca = caList(atoms);
  const mn = [Infinity, Infinity, Infinity], mx = [-Infinity, -Infinity, -Infinity];
  for (const a of atoms) for (let k = 0; k < 3; k++) { mn[k] = Math.min(mn[k], a.p[k]); mx[k] = Math.max(mx[k], a.p[k]); }
  const pad = maskRadius + 2 * h;
  const origin = mn.map((v) => Math.floor((v - pad) / h) * h);
  const n = [0, 1, 2].map((k) => Math.ceil((mx[k] + pad - origin[k]) / h) + 1);
  const total = n[0] * n[1] * n[2];
  const mask = new Int32Array(total).fill(-1);
  const r = Math.ceil(maskRadius / h), R2 = maskRadius * maskRadius;
  for (const a of atoms) {
    const g = [0, 1, 2].map((k) => Math.round((a.p[k] - origin[k]) / h));
    for (let dz = -r; dz <= r; dz++) for (let dy = -r; dy <= r; dy++) for (let dx = -r; dx <= r; dx++) {
      const i = g[0] + dx, j = g[1] + dy, k = g[2] + dz;
      if (i < 0 || j < 0 || k < 0 || i >= n[0] || j >= n[1] || k >= n[2]) continue;
      const x = origin[0] + i * h - a.p[0], y = origin[1] + j * h - a.p[1], z = origin[2] + k * h - a.p[2];
      if (x * x + y * y + z * z <= R2) mask[i + n[0] * (j + n[1] * k)] = 0;
    }
  }
  let P = 0; for (let i = 0; i < total; i++) if (mask[i] === 0) mask[i] = P++; else mask[i] = -1;
  const pts = new Float32Array(3 * P), boxIdx = new Int32Array(P);
  for (let k = 0; k < n[2]; k++) for (let j = 0; j < n[1]; j++) for (let i = 0; i < n[0]; i++) {
    const b = i + n[0] * (j + n[1] * k), p = mask[b]; if (p < 0) continue;
    pts[3 * p] = origin[0] + i * h; pts[3 * p + 1] = origin[1] + j * h; pts[3 * p + 2] = origin[2] + k * h; boxIdx[p] = b;
  }
  // nearest reference Cα of every point (for the local transforms)
  const nearCA = new Int32Array(P);
  const G = 6, hash = new Map(), hk = (x, y, z) => x + ',' + y + ',' + z;
  ca.forEach((a, i) => { const k = hk(Math.floor(a.p[0] / G), Math.floor(a.p[1] / G), Math.floor(a.p[2] / G)); if (!hash.has(k)) hash.set(k, []); hash.get(k).push(i); });
  for (let p = 0; p < P; p++) {
    const x = pts[3 * p], y = pts[3 * p + 1], z = pts[3 * p + 2], gx = Math.floor(x / G), gy = Math.floor(y / G), gz = Math.floor(z / G);
    let best = -1, bd = Infinity;
    for (let rr = 1; rr <= 3 && best < 0; rr++) {
      for (let a = -rr; a <= rr; a++) for (let b = -rr; b <= rr; b++) for (let c = -rr; c <= rr; c++) {
        const L = hash.get(hk(gx + a, gy + b, gz + c)); if (!L) continue;
        for (const i of L) { const q = ca[i].p, d = (q[0] - x) ** 2 + (q[1] - y) ** 2 + (q[2] - z) ** 2; if (d < bd) { bd = d; best = i; } }
      }
    }
    nearCA[p] = Math.max(0, best);
  }
  return { origin, n, h, P, pts, boxIdx, mask, nearCA, refCA: ca.map((a) => ({ chain: a.chain, resSeq: a.resSeq, resName: a.resName, p: a.p })) };
}

// ------------------------------------------------------------------ maps
function mtzCol(pm, l) { const j = pm.columns.findIndex((c) => c.label === l); if (j < 0) return null; const a = new Float32Array(pm.nref); for (let r = 0; r < pm.nref; r++) a[r] = pm.data[r * pm.ncol + j]; return a; }
function mapColumns(pm) {
  const labels = pm.columns.map((c) => c.label);
  for (const [f, p] of [['FWT', 'PHWT'], ['2FOFCWT', 'PH2FOFCWT'], ['2FOFCWT_iso-fill', 'PH2FOFCWT_iso-fill']]) if (labels.includes(f) && labels.includes(p)) return [f, p];
  throw new Error('no 2mFo−DFc map coefficients (FWT/PHWT) in the MTZ');
}
function s2Of(cellM, h, k, l) { const MT = [cellM[0], cellM[3], cellM[6], cellM[1], cellM[4], cellM[7], cellM[2], cellM[5], cellM[8]]; const q = [MT[0] * h + MT[1] * k + MT[2] * l, MT[3] * h + MT[4] * k + MT[5] * l, MT[6] * h + MT[7] * k + MT[8] * l]; return q[0] * q[0] + q[1] * q[1] + q[2] * q[2]; }
/* ⟨F²⟩ in shells of s² (Wilson-type scaling between data sets) */
function shellMeans(pm, cols, s2max, nb) {
  const cell = MR.makeCell(pm.cell), H = mtzCol(pm, 'H'), K = mtzCol(pm, 'K'), L = mtzCol(pm, 'L'), F = mtzCol(pm, cols[0]);
  const sum = new Float64Array(nb), cnt = new Float64Array(nb);
  for (let r = 0; r < pm.nref; r++) { if (!isFinite(F[r])) continue; const s2 = s2Of(cell.M, H[r], K[r], L[r]); if (s2 > s2max || s2 <= 0) continue; const b = Math.min(nb - 1, Math.floor(s2 / s2max * nb)); sum[b] += F[r] * F[r]; cnt[b]++; }
  return Array.from(sum, (s, i) => (cnt[i] > 10 ? s / cnt[i] : null));
}
/* one data set: 2mFo−DFc map at resolution d, scaled to the reference, sampled on the grid points (in σ units) */
function sampleDataset(d) {
  const pm = MR.parseMTZ(d.mtzBuf), cols = mapColumns(pm);
  const cell = MR.makeCell(pm.cell);
  const H = mtzCol(pm, 'H'), K = mtzCol(pm, 'K'), L = mtzCol(pm, 'L'), F = mtzCol(pm, cols[0]), PH = mtzCol(pm, cols[1]);
  const s2cut = 1 / (d.dres * d.dres);
  // isotropic B to the reference ⟨F²⟩ curve: ln(ref/this) = c − B s²/2 fitted over the common shells
  let B = 0;
  if (d.refShells) {
    const mine = shellMeans(pm, cols, d.refS2max, d.refShells.length);
    const xs = [], ys = [];
    mine.forEach((m, i) => { const r = d.refShells[i]; const s2 = (i + 0.5) / mine.length * d.refS2max; if (m && r && s2 <= s2cut) { xs.push(s2); ys.push(Math.log(r / m)); } });
    if (xs.length >= 4) { const mx = xs.reduce((a, b) => a + b) / xs.length, my = ys.reduce((a, b) => a + b) / ys.length; let sxy = 0, sxx = 0; xs.forEach((x, i) => { sxy += (x - mx) * (ys[i] - my); sxx += (x - mx) ** 2; }); B = -2 * sxy / sxx; B = Math.max(-40, Math.min(40, B)); }
  }
  const Fs = new Float32Array(pm.nref);
  for (let r = 0; r < pm.nref; r++) {
    if (!isFinite(F[r]) || !isFinite(PH[r])) { Fs[r] = NaN; continue; }
    const s2 = s2Of(cell.M, H[r], K[r], L[r]);
    Fs[r] = s2 > s2cut ? NaN : F[r] * Math.exp(-B * s2 / 4);
  }
  const syn = DVFFT.synthesize({ h: Int32Array.from(H), k: Int32Array.from(K), l: Int32Array.from(L), F: Fs, phi: PH, cell: pm.cell, symops: pm.symops, dmin: d.dres, rate: d.rate || 2.5, maxPoints: 20e6 });
  const N = syn.N, data = syn.data;
  let s = 0, s2 = 0; for (let i = 0; i < data.length; i++) { s += data[i]; s2 += data[i] * data[i]; }
  const mean = s / data.length, rms = Math.sqrt(Math.max(1e-20, s2 / data.length - mean * mean));
  // sample: reference point -> data set (local transform of the nearest reference Cα) -> fractional -> trilinear
  const P = d.P, pts = d.pts, nearCA = d.nearCA, T = d.local, out = new Float32Array(P), M = cell.M;
  const at = (i, j, k) => data[(((i % N[0]) + N[0]) % N[0]) + N[0] * ((((j % N[1]) + N[1]) % N[1]) + N[1] * (((k % N[2]) + N[2]) % N[2]))];
  for (let p = 0; p < P; p++) {
    const o = 12 * nearCA[p], x = pts[3 * p], y = pts[3 * p + 1], z = pts[3 * p + 2];
    const cx = T[o] * x + T[o + 1] * y + T[o + 2] * z + T[o + 9], cy = T[o + 3] * x + T[o + 4] * y + T[o + 5] * z + T[o + 10], cz = T[o + 6] * x + T[o + 7] * y + T[o + 8] * z + T[o + 11];
    const fx = (M[0] * cx + M[1] * cy + M[2] * cz) * N[0], fy = (M[3] * cx + M[4] * cy + M[5] * cz) * N[1], fz = (M[6] * cx + M[7] * cy + M[8] * cz) * N[2];
    const i = Math.floor(fx), j = Math.floor(fy), k = Math.floor(fz), u = fx - i, v = fy - j, w = fz - k;
    const c00 = at(i, j, k) * (1 - u) + at(i + 1, j, k) * u, c10 = at(i, j + 1, k) * (1 - u) + at(i + 1, j + 1, k) * u;
    const c01 = at(i, j, k + 1) * (1 - u) + at(i + 1, j, k + 1) * u, c11 = at(i, j + 1, k + 1) * (1 - u) + at(i + 1, j + 1, k + 1) * u;
    out[p] = (((c00 * (1 - v) + c10 * v) * (1 - w) + (c01 * (1 - v) + c11 * v) * w) - mean) / rms;
  }
  // normalise inside the mask too (each map then has mean 0 and unit spread over the analysed volume)
  let ms = 0, ms2 = 0; for (let p = 0; p < P; p++) { ms += out[p]; ms2 += out[p] * out[p]; }
  const mm = ms / P, mr = Math.sqrt(Math.max(1e-20, ms2 / P - mm * mm));
  for (let p = 0; p < P; p++) out[p] = (out[p] - mm) / mr;
  return { map: out, B, grid: N, cols };
}

// ------------------------------------------------------------------ statistics
function correlation(a, b, step) {
  step = step || 1; let sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0, n = 0;
  for (let i = 0; i < a.length; i += step) { const x = a[i], y = b[i]; sa += x; sb += y; saa += x * x; sbb += y * y; sab += x * y; n++; }
  const va = saa - sa * sa / n, vb = sbb - sb * sb / n; return va > 0 && vb > 0 ? (sab - sa * sb / n) / Math.sqrt(va * vb) : 0;
}
/* inverse of the standard normal CDF (Acklam) */
function normInv(p) {
  const a = [-3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2, 1.38357751867269e2, -3.066479806614716e1, 2.506628277459239], b = [-5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2, 6.680131188771972e1, -1.328068155288572e1], c = [-7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783], dd = [7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996, 3.754408661907416];
  const pl = 0.02425; let q, r;
  if (p < pl) { q = Math.sqrt(-2 * Math.log(p)); return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((dd[0] * q + dd[1]) * q + dd[2]) * q + dd[3]) * q + 1); }
  if (p > 1 - pl) { q = Math.sqrt(-2 * Math.log(1 - p)); return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((dd[0] * q + dd[1]) * q + dd[2]) * q + dd[3]) * q + 1); }
  q = p - 0.5; r = q * q; return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
}
/* map uncertainty σ_i: slope of the central part of the Q–Q plot of (ρ_i − μ) against normal quantiles */
function qqSigma(x, mu, step) {
  step = step || 3; const d = [];
  for (let i = 0; i < x.length; i += step) d.push(x[i] - mu[i]);
  d.sort((a, b) => a - b);
  const n = d.length; let sxy = 0, sxx = 0, sx = 0, sy = 0, m = 0;
  for (let i = 0; i < n; i++) { const q = normInv((i + 0.5) / n); if (q < -1.5 || q > 1.5) continue; sx += q; sy += d[i]; sxy += q * d[i]; sxx += q * q; m++; }
  const slope = (sxy - sx * sy / m) / (sxx - sx * sx / m);
  return Math.max(0.02, slope);
}

/* --- GPU kernel: for every (test data set, grid point): μ and σ_adj over its comparators, then z and μ out. --- */
const WGSL_Z = `
struct Params { nPts: u32, nTest: u32, K: u32, nMaps: u32, trim: f32, pad0: u32, pad1: u32, pad2: u32 };
@group(0) @binding(0) var<storage, read> maps: array<f32>;      // nMaps × nPts (map-major)
@group(0) @binding(1) var<storage, read> comps: array<u32>;     // nTest × K  (indices into maps)
@group(0) @binding(2) var<storage, read> tests: array<u32>;     // nTest     (index of the test map)
@group(0) @binding(3) var<storage, read> sig: array<f32>;       // nMaps     (σ_i)
@group(0) @binding(4) var<storage, read_write> zout: array<f32>; // nTest × nPts
@group(0) @binding(5) var<storage, read_write> mout: array<f32>; // nTest × nPts
@group(0) @binding(6) var<uniform> P: Params;
// ML spread s with per-map uncertainty σ_k: solve Σ_k[(d_k²/(s²+σ_k²)²) − 1/(s²+σ_k²)] = 0 by bisection, over the kept comparators
fn spread(base: u32, p: u32, mu: f32, keep: ptr<function, array<u32, 64>>, n: u32) -> f32 {
  var v = 0.0;
  for (var k = 0u; k < P.K; k++) { if ((*keep)[k] == 1u) { let d = maps[comps[base + k] * P.nPts + p] - mu; v += d * d; } }
  var lo = 0.0; var hi = sqrt(v / f32(max(n, 2u) - 1u)) * 2.0 + 0.5;
  for (var it = 0u; it < 24u; it++) {
    let s = 0.5 * (lo + hi); var gsum = 0.0;
    for (var k = 0u; k < P.K; k++) {
      if ((*keep)[k] == 0u) { continue; }
      let ci = comps[base + k]; let d = maps[ci * P.nPts + p] - mu; let sg = sig[ci];
      let w = s * s + sg * sg; gsum += d * d / (w * w) - 1.0 / w;
    }
    if (gsum > 0.0) { lo = s; } else { hi = s; }
  }
  return 0.5 * (lo + hi);
}
@compute @workgroup_size(128)
fn main(@builtin(global_invocation_id) g: vec3<u32>) {
  let p = g.x; let t = g.y;
  if (p >= P.nPts || t >= P.nTest) { return; }
  let base = t * P.K;
  var keep: array<u32, 64>;
  for (var k = 0u; k < 64u; k++) { keep[k] = select(0u, 1u, k < P.K); }
  var mu = 0.0;
  for (var k = 0u; k < P.K; k++) { mu += maps[comps[base + k] * P.nPts + p]; }
  mu = mu / f32(P.K);
  var sadj = spread(base, p, mu, &keep, P.K);
  // robust pass: comparators far from the fit (a ligand or a changed side chain in a comparator) are left out and μ, s are refitted
  if (P.trim > 0.0) {
    var n = 0u; var msum = 0.0;
    for (var k = 0u; k < P.K; k++) {
      let ci = comps[base + k]; let d = maps[ci * P.nPts + p] - mu; let sg = sig[ci];
      if (abs(d) <= P.trim * sqrt(sadj * sadj + sg * sg)) { n += 1u; msum += maps[ci * P.nPts + p]; } else { keep[k] = 0u; }
    }
    if (n >= max(4u, P.K / 2u) && n < P.K) { mu = msum / f32(n); sadj = spread(base, p, mu, &keep, n); }
  }
  let ti = tests[t]; let st = sig[ti];
  let x = maps[ti * P.nPts + p];
  zout[t * P.nPts + p] = (x - mu) / sqrt(sadj * sadj + st * st);
  mout[t * P.nPts + p] = mu;
}`;
/* the same statistics on the CPU (one point): μ, s over the comparators cm (values) with uncertainties cg */
function pointStats(cm, cg, K, p, trim) {
  const keep = new Uint8Array(K).fill(1);
  const spread = (mu, n) => {
    let v = 0; for (let k = 0; k < K; k++) if (keep[k]) { const d = cm[k][p] - mu; v += d * d; }
    let lo = 0, hi = Math.sqrt(v / (Math.max(n, 2) - 1)) * 2 + 0.5;
    for (let it = 0; it < 24; it++) { const s = 0.5 * (lo + hi); let g = 0; for (let k = 0; k < K; k++) { if (!keep[k]) continue; const d = cm[k][p] - mu, w = s * s + cg[k] * cg[k]; g += d * d / (w * w) - 1 / w; } if (g > 0) lo = s; else hi = s; }
    return 0.5 * (lo + hi);
  };
  let mu = 0; for (let k = 0; k < K; k++) mu += cm[k][p]; mu /= K;
  let sa = spread(mu, K);
  if (trim > 0) {
    let n = 0, ms = 0;
    for (let k = 0; k < K; k++) { const d = cm[k][p] - mu; if (Math.abs(d) <= trim * Math.sqrt(sa * sa + cg[k] * cg[k])) { n++; ms += cm[k][p]; } else keep[k] = 0; }
    if (n >= Math.max(4, K >> 1) && n < K) { mu = ms / n; sa = spread(mu, n); }
  }
  return [mu, sa];
}
function zmapsCPU(maps, nPts, tests, comps, K, sig, trim) {
  const nT = tests.length, Z = [], M = [];
  for (let t = 0; t < nT; t++) {
    const z = new Float32Array(nPts), m = new Float32Array(nPts), cs = comps.slice(t * K, t * K + K), mt = maps[tests[t]], st = sig[tests[t]];
    const cm = cs.map((c) => maps[c]), cg = cs.map((c) => sig[c]);
    for (let p = 0; p < nPts; p++) {
      const [mu, sa] = pointStats(cm, cg, K, p, trim || 0);
      z[p] = (mt[p] - mu) / Math.sqrt(sa * sa + st * st); m[p] = mu;
    }
    Z.push(z); M.push(m);
  }
  return { Z, M };
}
let gpuDev = null;
async function gpuDevice() {
  if (gpuDev) return gpuDev;
  if (typeof navigator === 'undefined' || !navigator.gpu) return null;
  const ad = await navigator.gpu.requestAdapter({ powerPreference: 'high-performance' }); if (!ad) return null;
  const lim = {}; for (const k of ['maxStorageBufferBindingSize', 'maxBufferSize']) if (ad.limits[k]) lim[k] = ad.limits[k];
  gpuDev = await ad.requestDevice({ requiredLimits: lim });
  gpuDev.lost.then(() => { gpuDev = null; });
  gpuDev._name = (ad.info && (ad.info.description || ad.info.vendor)) || 'WebGPU';
  return gpuDev;
}
/* maps: array of Float32Array(nPts); tests: map indices; comps: flat nTest×K; sig: per map. Chunked over points. */
async function zmapsGPU(maps, nPts, tests, comps, K, sig, progress, trim) {
  if (K > 64) throw new Error('at most 64 comparators on the GPU');
  const dev = await gpuDevice(); if (!dev) return null;
  const nMaps = maps.length, nT = tests.length;
  const maxBind = Math.min(dev.limits.maxStorageBufferBindingSize, dev.limits.maxBufferSize);
  const perPt = 4 * Math.max(nMaps, nT);
  let chunk = Math.max(1024, Math.floor(maxBind / perPt / 2));
  chunk = Math.min(chunk, nPts);
  const mod = dev.createShaderModule({ code: WGSL_Z });
  const pipe = dev.createComputePipeline({ layout: 'auto', compute: { module: mod, entryPoint: 'main' } });
  const sbuf = (arr, usage) => { const b = dev.createBuffer({ size: Math.max(16, arr.byteLength), usage: usage | GPUBufferUsage.COPY_DST }); dev.queue.writeBuffer(b, 0, arr); return b; };
  const compsB = sbuf(Uint32Array.from(comps), GPUBufferUsage.STORAGE), testsB = sbuf(Uint32Array.from(tests), GPUBufferUsage.STORAGE), sigB = sbuf(Float32Array.from(sig), GPUBufferUsage.STORAGE);
  const Z = tests.map(() => new Float32Array(nPts)), M = tests.map(() => new Float32Array(nPts));
  for (let p0 = 0; p0 < nPts; p0 += chunk) {
    const np = Math.min(chunk, nPts - p0);
    const packed = new Float32Array(nMaps * np);
    for (let m = 0; m < nMaps; m++) packed.set(maps[m].subarray(p0, p0 + np), m * np);
    const mapsB = sbuf(packed, GPUBufferUsage.STORAGE);
    const outSize = 4 * nT * np;
    const zB = dev.createBuffer({ size: outSize, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC }), mB = dev.createBuffer({ size: outSize, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC });
    const uni = dev.createBuffer({ size: 32, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST }); const ub = new ArrayBuffer(32); new Uint32Array(ub, 0, 4).set([np, nT, K, nMaps]); new Float32Array(ub, 16, 1)[0] = trim || 0; dev.queue.writeBuffer(uni, 0, ub);
    const bg = dev.createBindGroup({ layout: pipe.getBindGroupLayout(0), entries: [mapsB, compsB, testsB, sigB, zB, mB, uni].map((b, i) => ({ binding: i, resource: { buffer: b } })) });
    const enc = dev.createCommandEncoder(), pass = enc.beginComputePass();
    pass.setPipeline(pipe); pass.setBindGroup(0, bg); pass.dispatchWorkgroups(Math.ceil(np / 128), nT); pass.end();
    const rz = dev.createBuffer({ size: outSize, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST }), rm = dev.createBuffer({ size: outSize, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST });
    enc.copyBufferToBuffer(zB, 0, rz, 0, outSize); enc.copyBufferToBuffer(mB, 0, rm, 0, outSize);
    dev.queue.submit([enc.finish()]);
    await rz.mapAsync(GPUMapMode.READ); await rm.mapAsync(GPUMapMode.READ);
    const az = new Float32Array(rz.getMappedRange()), am = new Float32Array(rm.getMappedRange());
    for (let t = 0; t < nT; t++) { Z[t].set(az.subarray(t * np, (t + 1) * np), p0); M[t].set(am.subarray(t * np, (t + 1) * np), p0); }
    rz.unmap(); rm.unmap(); [mapsB, zB, mB, uni, rz, rm].forEach((b) => b.destroy());
    if (progress) progress(Math.min(1, (p0 + np) / nPts));
  }
  [compsB, testsB, sigB].forEach((b) => b.destroy());
  return { Z, M, backend: 'GPU · ' + dev._name };
}

// ------------------------------------------------------------------ events
/* clusters of z ≥ zcut (6-connected on the grid); kept when peak ≥ zpeak and volume ≥ vmin */
function findEvents(z, grid, o) {
  const { n, h, mask, boxIdx, pts } = grid, P = grid.P, seen = new Uint8Array(P), out = [], vox = h * h * h;
  const nb = [1, -1, n[0], -n[0], n[0] * n[1], -n[0] * n[1]];
  for (let p = 0; p < P; p++) {
    if (seen[p] || z[p] < o.zcut) continue;
    const stack = [p], members = []; seen[p] = 1;
    while (stack.length) {
      const q = stack.pop(); members.push(q);
      const b = boxIdx[q];
      for (const d of nb) { const b2 = b + d; if (b2 < 0 || b2 >= mask.length) continue; const q2 = mask[b2]; if (q2 < 0 || seen[q2] || z[q2] < o.zcut) continue; seen[q2] = 1; stack.push(q2); }
    }
    let peak = -Infinity, zsum = 0, cx = 0, cy = 0, cz = 0, wsum = 0, pk = members[0];
    for (const q of members) { const v = z[q]; if (v > peak) { peak = v; pk = q; } zsum += v; const w = v - o.zcut + 0.1; wsum += w; cx += w * pts[3 * q]; cy += w * pts[3 * q + 1]; cz += w * pts[3 * q + 2]; }
    const vol = members.length * vox;
    if (peak < o.zpeak || vol < o.vmin) continue;
    out.push({ members, peak, zmean: zsum / members.length, vol, zint: (zsum - o.zcut * members.length) * vox, centroid: [cx / wsum, cy / wsum, cz / wsum], peakPos: [pts[3 * pk], pts[3 * pk + 1], pts[3 * pk + 2]] });
  }
  // nearby clusters of one event are merged (PanDDA joins blobs closer than a few Å)
  out.sort((a, b) => b.peak - a.peak);
  const merged = [];
  for (const e of out) {
    const m = merged.find((x) => Math.hypot(x.centroid[0] - e.centroid[0], x.centroid[1] - e.centroid[1], x.centroid[2] - e.centroid[2]) < (o.mergeDist || 4));
    if (m) { const wa = m.zint + 1e-6, wb = e.zint + 1e-6; m.centroid = [0, 1, 2].map((q) => (m.centroid[q] * wa + e.centroid[q] * wb) / (wa + wb)); m.members = m.members.concat(e.members); m.vol += e.vol; m.zint += e.zint; m.nBlobs = (m.nBlobs || 1) + 1; } else merged.push(Object.assign({ nBlobs: 1 }, e));
  }
  return merged;
}
/* background density correction: BDC where the local correlation of the event map with μ falls furthest below the global */
function estimateBDC(x, mu, local, step) {
  let best = { bdc: 0, diff: -Infinity, local: null, global: null }, curve = [];
  const g = [], sub = step || 7;
  for (let i = 0; i < x.length; i += sub) g.push(i);
  for (let k = 0; k <= 48; k++) {
    const b = +(k * 0.02).toFixed(2); if (b > 0.96) break;
    const s = 1 / (1 - b);
    const corr = (idx) => { let sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0, n = 0; for (const i of idx) { const e = (x[i] - b * mu[i]) * s, m = mu[i]; sa += e; sb += m; saa += e * e; sbb += m * m; sab += e * m; n++; } const va = saa - sa * sa / n, vb = sbb - sb * sb / n; return va > 0 && vb > 0 ? (sab - sa * sb / n) / Math.sqrt(va * vb) : 0; };
    const cl = corr(local), cg = corr(g), diff = cg - cl;
    curve.push([b, cl, cg]);
    if (diff > best.diff) best = { bdc: b, diff, local: cl, global: cg };
  }
  best.curve = curve;
  return best;
}
/* points of the grid within r Å of the event members (the region the BDC is judged on) */
function regionAround(members, grid, r) {
  const { n, h, mask, boxIdx } = grid, R = Math.ceil(r / h), set = new Set();
  for (const q of members) {
    const b = boxIdx[q], i0 = b % n[0], j0 = Math.floor(b / n[0]) % n[1], k0 = Math.floor(b / (n[0] * n[1]));
    for (let dk = -R; dk <= R; dk++) for (let dj = -R; dj <= R; dj++) for (let di = -R; di <= R; di++) {
      if (di * di + dj * dj + dk * dk > R * R) continue;
      const i = i0 + di, j = j0 + dj, k = k0 + dk; if (i < 0 || j < 0 || k < 0 || i >= n[0] || j >= n[1] || k >= n[2]) continue;
      const p = mask[i + n[0] * (j + n[1] * k)]; if (p >= 0) set.add(p);
    }
  }
  return Array.from(set);
}
/* box of the grid around a centre (for the viewer and the CCP4 export): x, μ and z as Int16 (×1000 σ) */
function boxAround(grid, centre, r, arrays) {
  const { n, h, mask, origin } = grid;
  const lo = [0, 1, 2].map((k) => Math.max(0, Math.floor((centre[k] - r - origin[k]) / h))), hi = [0, 1, 2].map((k) => Math.min(n[k] - 1, Math.ceil((centre[k] + r - origin[k]) / h)));
  const bn = [0, 1, 2].map((k) => hi[k] - lo[k] + 1), tot = bn[0] * bn[1] * bn[2];
  const outs = arrays.map(() => new Int16Array(tot));
  const inMask = new Uint8Array(tot);
  for (let k = 0; k < bn[2]; k++) for (let j = 0; j < bn[1]; j++) for (let i = 0; i < bn[0]; i++) {
    const p = mask[(lo[0] + i) + n[0] * ((lo[1] + j) + n[1] * (lo[2] + k))], o = i + bn[0] * (j + bn[1] * k);
    if (p < 0) continue; inMask[o] = 1;
    arrays.forEach((a, m) => { outs[m][o] = Math.max(-32767, Math.min(32767, Math.round(a[p] * 1000))); });
  }
  return { origin: [0, 1, 2].map((k) => origin[k] + lo[k] * h), n: bn, h, data: outs, inMask };
}

// ------------------------------------------------------------------ worker dispatch
async function dispatch(d, post) {
  try {
    if (d.kind === 'sample') {
      const r = sampleDataset(d);
      post({ type: 'done', map: r.map, B: r.B, grid: r.grid }, [r.map.buffer]);
    } else if (d.kind === 'zmaps') {
      let res = null;
      if (d.dev === 'gpu') { try { res = await zmapsGPU(d.maps, d.nPts, d.tests, d.comps, d.K, d.sig, (f) => post({ type: 'progress', f }), d.trim); } catch (e) { post({ type: 'log', m: 'GPU failed (' + e.message + '); using the CPU.' }); res = null; } }
      if (!res) { res = zmapsCPU(d.maps, d.nPts, d.tests, d.comps, d.K, d.sig, d.trim); res.backend = 'CPU'; }
      post({ type: 'done', Z: res.Z, M: res.M, backend: res.backend }, res.Z.map((a) => a.buffer).concat(res.M.map((a) => a.buffer)));
    } else throw new Error('unknown job ' + d.kind);
  } catch (err) { post({ type: 'error', message: err && err.message ? err.message : String(err), stack: err && err.stack }); }
}

Object.assign(EV, { parseAtoms, caList, pdbHeader, superpose, apply, invert, alignToReference, buildGrid, mapColumns, shellMeans, sampleDataset, correlation, normInv, qqSigma, pointStats, zmapsCPU, zmapsGPU, gpuDevice, findEvents, estimateBDC, regionAround, boxAround, dispatch, WGSL_Z });
if (typeof module !== 'undefined' && module.exports) module.exports = EV;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

self.onmessage = (e) => EV.dispatch(e.data, (m, tr) => self.postMessage(m, tr || []));
