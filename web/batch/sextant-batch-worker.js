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
const MR_VERSION = '0.1.4.0'; // bump on every change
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

// ------------------------------------------------------------------ alternative space groups (Phaser's SGALTERNATIVE ALL)
/* Screw axes come from systematic absences, which are often ambiguous (few axial reflections, weak or missing ones), and
 * enantiomorphs (P41/P43, P3121/P3221, …) give identical intensities. The rotation function depends only on the point
 * group, so after it the translation function is run in every space group with the same point group and lattice; the
 * best-scoring one is kept, exactly as Phaser does with SGALTERNATIVE SELECT ALL. */
const SG_TABLE = [
  [1, 'P 1', 'P', []], [3, 'P 1 2 1', 'P', ['-X,Y,-Z']], [4, 'P 1 21 1', 'P', ['-X,Y+1/2,-Z']], [5, 'C 1 2 1', 'C', ['-X,Y,-Z']],
  [16, 'P 2 2 2', 'P', ['-X,-Y,Z', '-X,Y,-Z']], [17, 'P 2 2 21', 'P', ['-X,-Y,Z+1/2', '-X,Y,-Z+1/2']], [18, 'P 21 21 2', 'P', ['-X,-Y,Z', '-X+1/2,Y+1/2,-Z']],
  [19, 'P 21 21 21', 'P', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2']], [20, 'C 2 2 21', 'C', ['-X,-Y,Z+1/2', '-X,Y,-Z+1/2']], [21, 'C 2 2 2', 'C', ['-X,-Y,Z', '-X,Y,-Z']],
  [22, 'F 2 2 2', 'F', ['-X,-Y,Z', '-X,Y,-Z']], [23, 'I 2 2 2', 'I', ['-X,-Y,Z', '-X,Y,-Z']], [24, 'I 21 21 21', 'I', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2']],
  [75, 'P 4', 'P', ['-Y,X,Z']], [76, 'P 41', 'P', ['-Y,X,Z+1/4']], [77, 'P 42', 'P', ['-Y,X,Z+1/2']], [78, 'P 43', 'P', ['-Y,X,Z+3/4']],
  [79, 'I 4', 'I', ['-Y,X,Z']], [80, 'I 41', 'I', ['-Y,X+1/2,Z+1/4']],
  [89, 'P 4 2 2', 'P', ['-Y,X,Z', '-X,Y,-Z']], [90, 'P 4 21 2', 'P', ['-Y+1/2,X+1/2,Z', '-X+1/2,Y+1/2,-Z']], [91, 'P 41 2 2', 'P', ['-Y,X,Z+1/4', '-X,Y,-Z']],
  [92, 'P 41 21 2', 'P', ['-Y+1/2,X+1/2,Z+1/4', '-X+1/2,Y+1/2,-Z+1/4']], [93, 'P 42 2 2', 'P', ['-Y,X,Z+1/2', '-X,Y,-Z']], [94, 'P 42 21 2', 'P', ['-Y+1/2,X+1/2,Z+1/2', '-X+1/2,Y+1/2,-Z+1/2']],
  [95, 'P 43 2 2', 'P', ['-Y,X,Z+3/4', '-X,Y,-Z']], [96, 'P 43 21 2', 'P', ['-Y+1/2,X+1/2,Z+3/4', '-X+1/2,Y+1/2,-Z+3/4']], [97, 'I 4 2 2', 'I', ['-Y,X,Z', '-X,Y,-Z']],
  [98, 'I 41 2 2', 'I', ['-Y,X+1/2,Z+1/4', '-X+1/2,Y,-Z+3/4']],
  [143, 'P 3', 'P', ['-Y,X-Y,Z']], [144, 'P 31', 'P', ['-Y,X-Y,Z+1/3']], [145, 'P 32', 'P', ['-Y,X-Y,Z+2/3']], [146, 'H 3', 'R', ['-Y,X-Y,Z']],
  [149, 'P 3 1 2', 'P', ['-Y,X-Y,Z', '-Y,-X,-Z']], [150, 'P 3 2 1', 'P', ['-Y,X-Y,Z', 'Y,X,-Z']], [151, 'P 31 1 2', 'P', ['-Y,X-Y,Z+1/3', '-Y,-X,-Z+2/3']],
  [152, 'P 31 2 1', 'P', ['-Y,X-Y,Z+1/3', 'Y,X,-Z']], [153, 'P 32 1 2', 'P', ['-Y,X-Y,Z+2/3', '-Y,-X,-Z+1/3']], [154, 'P 32 2 1', 'P', ['-Y,X-Y,Z+2/3', 'Y,X,-Z']],
  [155, 'H 3 2', 'R', ['-Y,X-Y,Z', 'Y,X,-Z']],
  [168, 'P 6', 'P', ['X-Y,X,Z']], [169, 'P 61', 'P', ['X-Y,X,Z+1/6']], [170, 'P 65', 'P', ['X-Y,X,Z+5/6']], [171, 'P 62', 'P', ['X-Y,X,Z+1/3']], [172, 'P 64', 'P', ['X-Y,X,Z+2/3']], [173, 'P 63', 'P', ['X-Y,X,Z+1/2']],
  [177, 'P 6 2 2', 'P', ['X-Y,X,Z', 'Y,X,-Z']], [178, 'P 61 2 2', 'P', ['X-Y,X,Z+1/6', 'Y,X,-Z+1/3']], [179, 'P 65 2 2', 'P', ['X-Y,X,Z+5/6', 'Y,X,-Z+2/3']],
  [180, 'P 62 2 2', 'P', ['X-Y,X,Z+1/3', 'Y,X,-Z+2/3']], [181, 'P 64 2 2', 'P', ['X-Y,X,Z+2/3', 'Y,X,-Z+1/3']], [182, 'P 63 2 2', 'P', ['X-Y,X,Z+1/2', 'Y,X,-Z']],
  [195, 'P 2 3', 'P', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y']], [196, 'F 2 3', 'F', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y']], [197, 'I 2 3', 'I', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y']],
  [198, 'P 21 3', 'P', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'Z,X,Y']], [199, 'I 21 3', 'I', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'Z,X,Y']],
  [207, 'P 4 3 2', 'P', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y', 'Y,X,-Z']], [208, 'P 42 3 2', 'P', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y', 'Y+1/2,X+1/2,-Z+1/2']],
  [209, 'F 4 3 2', 'F', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y', 'Y,X,-Z']], [210, 'F 41 3 2', 'F', ['-X,-Y+1/2,Z+1/2', '-X+1/2,Y+1/2,-Z', 'Z,X,Y', 'Y+3/4,X+1/4,-Z+3/4']],
  [211, 'I 4 3 2', 'I', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y', 'Y,X,-Z']], [212, 'P 43 3 2', 'P', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'Z,X,Y', 'Y+1/4,X+3/4,-Z+3/4']],
  [213, 'P 41 3 2', 'P', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'Z,X,Y', 'Y+3/4,X+1/4,-Z+1/4']], [214, 'I 41 3 2', 'I', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'Z,X,Y', 'Y+3/4,X+1/4,-Z+1/4']],
];
const CENT_T = { P: [[0, 0, 0]], C: [[0, 0, 0], [0.5, 0.5, 0]], I: [[0, 0, 0], [0.5, 0.5, 0.5]], F: [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]], R: [[0, 0, 0], [2 / 3, 1 / 3, 1 / 3], [1 / 3, 2 / 3, 2 / 3]] };
const frac1 = (v) => { let x = v - Math.floor(v); if (x > 1 - 1e-6) x = 0; return x; };
function opMul(a, b) { return { R: M3.mul(a.R, b.R), t: M3.vec(a.R, b.t).map((v, i) => frac1(v + a.t[i])) }; }
function opText(op) {
  const ax = ['X', 'Y', 'Z'];
  const fr = (v) => { const x = frac1(v); if (x < 1e-6) return ''; const d = [2, 3, 4, 6, 12].find((q) => Math.abs(x * q - Math.round(x * q)) < 1e-6) || 12; return '+' + Math.round(x * d) + '/' + d; };
  return [0, 1, 2].map((i) => { let s = ''; for (let j = 0; j < 3; j++) { const c = op.R[i * 3 + j]; if (c === 1) s += (s ? '+' : '') + ax[j]; else if (c === -1) s += '-' + ax[j]; } return s + fr(op.t[i]); }).join(',');
}
function groupOps(gens, lattice) {
  const key = (o) => o.R.join(',') + '|' + o.t.map((v) => Math.round(frac1(v) * 24) % 24).join(',');
  let ops = [{ R: [1, 0, 0, 0, 1, 0, 0, 0, 1], t: [0, 0, 0] }]; const seen = new Set([key(ops[0])]);
  const g = gens.map((s) => parseSymop(s));
  for (let grow = true; grow;) { grow = false; for (const a of ops.slice()) for (const b of g) { const c = opMul(b, a); const k = key(c); if (!seen.has(k)) { seen.add(k); ops.push(c); grow = true; } } }
  const full = []; for (const c of CENT_T[lattice]) for (const o of ops) full.push({ R: o.R, t: o.t.map((v, i) => frac1(v + c[i])) });
  return full;
}
// orthorhombic groups in their other axis settings (screw axes along a, b or c are all distinct candidates)
function permutedOps(ops, k) {
  const P = k === 1 ? [0, 0, 1, 1, 0, 0, 0, 1, 0] : [0, 1, 0, 0, 0, 1, 1, 0, 0]; // x'=z,y'=x,z'=y (and inverse)
  const Pi = M3.T(P);
  return ops.map((o) => ({ R: M3.mul(M3.mul(P, o.R), Pi).map((v) => Math.round(v)), t: M3.vec(P, o.t).map(frac1) }));
}
function orthoName(lattice, ops) {
  const screw = [0, 1, 2].map((ax) => ops.some((o) => { const d = [0, 1, 2].map((i) => o.R[i * 3 + ax]); const along = d[ax] === 1 && [0, 1, 2].every((i) => i === ax || o.R[i * 3 + i] === -1); return along && Math.abs(frac1(o.t[ax]) - 0.5) < 1e-6 && [0, 1, 2].every((i) => i === ax || true); }));
  return `${lattice} ${screw.map((s) => (s ? '21' : '2')).join(' ')}`;
}
function rotSetKey(ops) { return [...new Set(ops.map((o) => o.R.map((v) => Math.round(v)).join(',')))].sort().join(';'); }
function opSetKey(ops) { return ops.map((o) => o.R.map((v) => Math.round(v)).join(',') + '|' + o.t.map((v) => Math.round(frac1(v) * 24) % 24).join(',')).sort().join(';'); }
function spaceGroupAlternatives(ops, spgName) {
  const rk = rotSetKey(ops), n = ops.length, inKey = opSetKey(ops);
  const out = [], keys = new Set();
  for (const [num, name, lat, gens] of SG_TABLE) {
    const base = groupOps(gens, lat);
    const variants = [{ ops: base, name }];
    if (num >= 16 && num <= 24) for (const k of [1, 2]) variants.push({ ops: permutedOps(base, k), name: null });
    for (const v of variants) {
      if (v.ops.length !== n || rotSetKey(v.ops) !== rk) continue;
      const kk = opSetKey(v.ops); if (keys.has(kk)) continue; keys.add(kk);
      let nm = v.name || orthoName(lat, v.ops);
      if (num >= 16 && num <= 24 && !v.name) nm = orthoName(lat, v.ops);
      out.push({ number: num, name: nm, ops: v.ops.map(opText), input: kk === inKey });
    }
  }
  if (!out.some((s) => s.input)) out.unshift({ number: 0, name: spgName, ops: ops.map((o) => o.text || opText(o)), input: true });
  // the input group first, then its enantiomorph, then the rest
  return out.sort((a, b) => (b.input - a.input));
}
// the same MTZ with another space group of the same point group (header only: the reflections do not change)
function mtzWithSpaceGroup(mtz, sg) {
  return Object.assign({}, mtz, { symops: sg.ops.map((s) => parseSymop(s)), spgName: sg.name, spgNumber: sg.number || 0, syminf: undefined });
}
function mtzBufferWithSpaceGroup(buf, sg) {
  const u8 = new Uint8Array(buf.slice(0)); const dv = new DataView(u8.buffer);
  let le = (u8[8] >> 4) !== 1; let p = dv.getInt32(4, le); if (!(p > 20 && (p - 1) * 4 < u8.length)) { le = !le; p = dv.getInt32(4, le); }
  const h0 = (p - 1) * 4; const recs = []; let symStart = -1, nSym = 0, symiAt = -1, endAt = -1;
  for (let o = h0; o + 80 <= u8.length; o += 80) {
    const rec = String.fromCharCode(...u8.subarray(o, o + 80)); const key = rec.slice(0, 4).toUpperCase();
    if (key === 'SYMM') { if (symStart < 0) symStart = o; nSym++; }
    if (key === 'SYMI') symiAt = o;
    if (rec.trim() === 'END' || key === 'END ') { endAt = o; break; }
  }
  if (symStart < 0 || nSym !== sg.ops.length) throw new Error('cannot rewrite the MTZ symmetry header');
  const put = (o, s) => { s = (s + ' '.repeat(80)).slice(0, 80); for (let i = 0; i < 80; i++) u8[o + i] = s.charCodeAt(i) & 0xff; };
  sg.ops.forEach((s, i) => put(symStart + 80 * i, 'SYMM ' + s));
  if (symiAt >= 0) {
    const old = String.fromCharCode(...u8.subarray(symiAt, symiAt + 80));
    const f = old.slice(6).trim().split(/\s+/); const pgm = /'[^']*'\s*'([^']*)'/.exec(old);
    put(symiAt, `SYMINF ${String(f[0]).padStart(3)} ${String(f[1]).padStart(3)} ${f[2]} ${String(sg.number || 0).padStart(5)} '${sg.name}' '${pgm ? pgm[1] : 'PG1'}'`);
  }
  return u8.buffer;
}

// translation search for the first copy in one space group: best refined candidate
async function trySpaceGroup(sg, data, model, peaks, opts, backend, cell, rms, isCPU, log) {
  const ops = sg.ops.map((s) => parseSymop(s));
  const d2 = Object.assign({}, data, { ops, spgName: sg.name });
  const refl = prepareReflections(d2, { dlow: opts.dlow, dhigh: opts.dhigh, rms, maxRefl: opts.maxRefl || (isCPU ? 4000 : 0) });
  const reflRef = isCPU && refl.nr > 1500 ? prepareReflections(d2, { dlow: opts.dlow, dhigh: opts.dhigh, rms, maxRefl: 1500 }) : refl;
  const sym = refl.sym; const box = searchBox(sym, cell, opts.dhigh / (isCPU ? 2.5 : 3), true);
  const cands = [];
  const nP = Math.min(peaks.length, isCPU ? 3 : 6);
  for (let pi = 0; pi < nP; pi++) {
    const p = peaks[pi]; const c = await backend.modelSF(model, refl, p.q);
    const tf = await backend.translationScores(refl, c, null, box, null); const ts = stats(tf);
    for (const t of pickTranslationPeaks(tf, box, cell, 2, 3.0)) cands.push({ q: p.q, t: t.t, tfScore: t.score, tfz: (t.score - ts.mean) / ts.sd, rf: p });
    await tick();
  }
  for (const c of cands) c.clash = packingClash(model, c, [], cell, sym);
  let good = cands.filter((c) => c.clash <= 0.10); if (!good.length) good = cands.slice().sort((a, b) => a.clash - b.clash).slice(0, 2);
  good.sort((a, b) => b.tfz - a.tfz);
  let best = null;
  for (const c of good.slice(0, isCPU ? 1 : 2)) {
    const r = await refinePose(backend, model, reflRef, { q: c.q, t: c.t }, null, cell, { maxIter: isCPU ? 15 : 30, tick });
    const cc = reflRef === refl ? r.cc : (await backend.poseScores(model, refl, [r.pose], null))[0];
    if (!best || cc > best.cc) best = { cc, tfz: c.tfz, rfz: c.rf.z, clash: c.clash };
  }
  return Object.assign({ sg, data: d2, refl, reflRef, sym }, best || { cc: -1, tfz: 0, rfz: 0, clash: 1 });
}


// ------------------------------------------------------------------ pipeline principal
async function runMR(data, model, opts, backend, ui = {}) {
  data = Object.assign({}, data);
  const log = ui.log || (() => {});
  const stage = ui.stage || (() => {});
  const progress = ui.progress || (async () => {});
  const isCPU = backend.name === 'CPU';
  const t0 = Date.now();
  const elapsed = () => ((Date.now() - t0) / 1000).toFixed(1) + ' s';
  const rms = opts.rms != null ? opts.rms : chothiaLeskRms((opts.identity || 40) / 100);
  let refl = prepareReflections(data, { dlow: opts.dlow, dhigh: opts.dhigh, rms, maxRefl: opts.maxRefl || (isCPU ? 4000 : 0) });
  let { sym } = refl;
  const cell = data.cell;
  let reflRef = isCPU && refl.nr > 1500 ? prepareReflections(data, { dlow: opts.dlow, dhigh: opts.dhigh, rms, maxRefl: 1500 }) : refl;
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

  // --- alternative space groups of the same point group (screw axes and enantiomorphs), scored on the first copy
  let sgChoice = null, sgTests = null;
  const alts = opts.sgAlternatives === false ? [] : spaceGroupAlternatives(data.ops, data.spgName);
  if (alts.length > 1 && peaks.length) {
    stage(`Testing ${alts.length} space groups of the same point group`);
    log(`Alternative space groups (same point group, scored by the translation function of the first copy): ${alts.map((a) => a.name).join(', ')}`);
    sgTests = [];
    for (let i = 0; i < alts.length; i++) {
      stage(`Space group ${i + 1}/${alts.length}: ${alts[i].name}`);
      const r = await trySpaceGroup(alts[i], data, model, peaks, opts, backend, cell, rms, isCPU, log);
      sgTests.push(r);
      log(`   ${alts[i].name.padEnd(12)} TFZ ${r.tfz.toFixed(1).padStart(5)}  CC ${r.cc.toFixed(3)}  clashes ${(100 * r.clash).toFixed(0).padStart(3)}%${alts[i].input ? '   (space group of the data file)' : ''}`);
      await progress(0.37 + 0.08 * (i + 1) / alts.length);
    }
    const sgScore = (r) => r.cc - (r.clash > 0.10 ? 1 : 0); // a packing failure disqualifies a space group
    const ranked = sgTests.slice().sort((a, b) => sgScore(b) - sgScore(a));
    const win = ranked[0], inp = sgTests.find((r) => r.sg.input) || sgTests[0];
    const alt2 = ranked.find((r) => r !== inp);
    // switch only when the alternative is clearly better than the data file's group (ties keep the file's choice)
    if (win !== inp && sgScore(win) > sgScore(inp) + 0.02) {
      sgChoice = { name: win.sg.name, number: win.sg.number, ops: win.sg.ops, from: data.spgName };
      log(`Space group: ${win.sg.name} (CC ${win.cc.toFixed(3)}, TFZ ${win.tfz.toFixed(1)}) instead of ${data.spgName} from the data file (CC ${inp.cc.toFixed(3)}, TFZ ${inp.tfz.toFixed(1)}). The data are unchanged; the output model, phased MTZ and refinement use ${win.sg.name}.`);
      data = win.data; refl = win.refl; reflRef = win.reflRef; sym = win.sym;
    } else log(`Space group: ${data.spgName}, as in the data file${alt2 ? ` (best alternative ${alt2.sg.name}, CC ${alt2.cc.toFixed(3)})` : ''}.`);
  }

  // --- funções de translação e posicionamento das cópias
  const nCopies = opts.copies || 1;
  const placed = [];
  const solutions = [];
  const spacing = opts.dhigh / (isCPU ? 2.5 : 3);
  const tfPerRot = opts.nTransPeaks || 3;
  let lastTF = null, stoppedAt = null;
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
    if (!good.length && copy > 0) {
      /* No position for this copy packs against the copies already placed. The strongest candidates are then almost
       * always the previous copy again (same rotation, same translation, 100% of the CA clashing): the translation
       * function rewards doubling what is already in the cell. Placing it would give a model with two chains on top of
       * each other and a barely higher CC, so the search stops here: the asymmetric unit holds fewer copies than asked. */
      const b = cands.slice().sort((a, c) => c.tfz - a.tfz)[0];
      if (opts.verbose) for (const c of cands) log(`   candidate  RFZ ${c.rf.z.toFixed(1).padStart(5)}  TFZ ${c.tfz.toFixed(1).padStart(5)}  CC ${c.tfScore.toFixed(3)}  clashes ${(100 * c.clash).toFixed(0).padStart(3)}%  t = (${c.t.map((v) => v.toFixed(3)).join(', ')})`);
      log(`Copy ${copy + 1}: no position packs against the ${copy} cop${copy > 1 ? 'ies' : 'y'} already placed (best candidate TFZ ${b ? b.tfz.toFixed(1) : '—'} with ${b ? (100 * b.clash).toFixed(0) : '—'}% of its CA atoms clashing). The asymmetric unit most likely holds ${copy} cop${copy > 1 ? 'ies' : 'y'} of this search model; stopping here.`);
      stoppedAt = copy;
      break;
    }
    if (!good.length) { log(`Copy ${copy + 1}: every candidate failed the packing test; keeping the three with fewest clashes.`); good = cands.slice().sort((a, b) => a.clash - b.clash).slice(0, 3); }
    good.sort((a, b) => (b.tfz - a.tfz) || (b.tfScore - a.tfScore));
    // first copy only: a candidate with a much stronger signal than all accepted ones but rejected by the packing test is
    // refined anyway, with a warning (long loops or flexible termini of the model can clash with a symmetry mate)
    const bestGood = good.length ? good[0].tfz : 0;
    const strongRejected = copy > 0 ? [] : cands.filter((c) => c.clash > maxClash && c.tfz >= 8 && c.tfz > 1.5 * bestGood).sort((a, b) => b.tfz - a.tfz);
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
    if (copy > 0 && best.clashRef > Math.max(0.25, 2 * maxClash)) {
      // after rigid-body refinement the chosen pose still sits on a placed copy or a symmetry mate: not a solution
      log(`Copy ${copy + 1}: the best refined pose (TFZ ${best.tfz.toFixed(1)}, CC ${ccFixed.toFixed(3)} → ${best.cc.toFixed(3)}) has ${(100 * best.clashRef).toFixed(0)}% of its CA atoms clashing; rejected. The asymmetric unit most likely holds ${copy} cop${copy > 1 ? 'ies' : 'y'} of this search model; stopping here.`);
      stoppedAt = copy;
      break;
    }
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
    sg: sgChoice, sgTests: sgTests ? sgTests.map((r) => ({ name: r.sg.name, number: r.sg.number, cc: r.cc, tfz: r.tfz, rfz: r.rfz, clash: r.clash, input: !!r.sg.input })) : null, spgName: data.spgName,
    solutions, ccFinal, pdb, lastTF, copiesAsked: nCopies, stoppedAt, rotationPeaks: peaks.map((p) => ({ z: p.z, score: p.score, euler: p.euler })),
    rfStats: rfs, rfHist, refl: { nr: refl.nr, res: refl.resRange }, rms, matthews: mt, step, nRot: rots.length, time: (Date.now() - t0) / 1000,
  };
}

function verdict(sol, copy, sym) {
  if (sym.nOps === 1 && copy === 0) {
    return sol.rfz > 5 ? { level: 2, label: 'probable (P1: only the rotation is informative)' } : { level: 0, label: 'uncertain (P1)' };
  }
  if (sol.clash > 0.25) return { level: 0, label: `rejected by packing (${(100 * sol.clash).toFixed(0)}% of CA clashing)` };
  if (sol.tfz >= 8 && sol.clash <= 0.05) return { level: 3, label: 'clear solution' };
  if (sol.tfz >= 8 && sol.clash <= 0.10) return { level: 2, label: 'probable (some clashes)' };
  if (sol.tfz >= 6 && sol.clash <= 0.10) return { level: 2, label: 'probable' };
  if (sol.tfz >= 6) return { level: 1, label: `possible (${(100 * sol.clash).toFixed(0)}% of CA clashing)` };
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
  phasedMTZ, pdbToMmcif, spaceGroupAlternatives, mtzWithSpaceGroup, mtzBufferWithSpaceGroup, SG_TABLE, formFactor, besselRatio, parseSequences, looksLikeNucleotide, proteinMass, modelChainSequences, alignSequences, modelTargetIdentity, chainSummary, chainMapping, modelChains,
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

/* X-ray form factors: Cromer-Mann coefficients (a1..a4, b1..b4, c) from International Tables for
 * Crystallography Vol. C (1992), neutral atoms. */
(function (root) { const RF = root.RF || (root.RF = {}); RF.IT92 = {"H":[0.493002,0.322912,0.140191,0.04081,10.5109,26.1257,3.14236,57.7997,0.003038],"HE":[0.8734,0.6309,0.3112,0.178,9.1037,3.3568,22.9276,0.9821,0.0064],"LI":[1.1282,0.7508,0.6175,0.4653,3.9546,1.0524,85.3905,168.261,0.0377],"BE":[1.5919,1.1278,0.5391,0.7029,43.6427,1.8623,103.483,0.542,0.0385],"B":[2.0545,1.3326,1.0979,0.7068,23.2185,1.021,60.3498,0.1403,-0.1932],"C":[2.31,1.02,1.5886,0.865,20.8439,10.2075,0.5687,51.6512,0.2156],"N":[12.2126,3.1322,2.0125,1.1663,0.0057,9.8933,28.9975,0.5826,-11.529],"O":[3.0485,2.2868,1.5463,0.867,13.2771,5.7011,0.3239,32.9089,0.2508],"F":[3.5392,2.6412,1.517,1.0243,10.2825,4.2944,0.2615,26.1476,0.2776],"NE":[3.9553,3.1125,1.4546,1.1251,8.4042,3.4262,0.2306,21.7184,0.3515],"NA":[4.7626,3.1736,1.2674,1.1128,3.285,8.8422,0.3136,129.424,0.676],"MG":[5.4204,2.1735,1.2269,2.3073,2.8275,79.2611,0.3808,7.1937,0.8584],"AL":[6.4202,1.9002,1.5936,1.9646,3.0387,0.7426,31.5472,85.0886,1.1151],"SI":[6.2915,3.0353,1.9891,1.541,2.4386,32.3337,0.6785,81.6937,1.1407],"P":[6.4345,4.1791,1.78,1.4908,1.9067,27.157,0.526,68.1645,1.1149],"S":[6.9053,5.2034,1.4379,1.5863,1.4679,22.2151,0.2536,56.172,0.8669],"CL":[11.4604,7.1964,6.2556,1.6455,0.0104,1.1662,18.5194,47.7784,-9.5574],"AR":[7.4845,6.7723,0.6539,1.6442,0.9072,14.8407,43.8983,33.3929,1.4445],"K":[8.2186,7.4398,1.0519,0.8659,12.7949,0.7748,213.187,41.6841,1.4228],"CA":[8.6266,7.3873,1.5899,1.0211,10.4421,0.6599,85.7484,178.437,1.3751],"SC":[9.189,7.3679,1.6409,1.468,9.0213,0.5729,136.108,51.3531,1.3329],"TI":[9.7595,7.3558,1.6991,1.9021,7.8508,0.5,35.6338,116.105,1.2807],"V":[10.2971,7.3511,2.0703,2.0571,6.8657,0.4385,26.8938,102.478,1.2199],"CR":[10.6406,7.3537,3.324,1.4922,6.1038,0.392,20.2626,98.7399,1.1832],"MN":[11.2819,7.3573,3.0193,2.2441,5.3409,0.3432,17.8674,83.7543,1.0896],"FE":[11.7695,7.3573,3.5222,2.3045,4.7611,0.3072,15.3535,76.8805,1.0369],"CO":[12.2841,7.3409,4.0034,2.3488,4.2791,0.2784,13.5359,71.1692,1.0118],"NI":[12.8376,7.292,4.4438,2.38,3.8785,0.2565,12.1763,66.3421,1.0341],"CU":[13.338,7.1676,5.6158,1.6735,3.5828,0.247,11.3966,64.8126,1.191],"ZN":[14.0743,7.0318,5.1652,2.41,3.2655,0.2333,10.3163,58.7097,1.3041],"GA":[15.2354,6.7006,4.3591,2.9623,3.0669,0.2412,10.7805,61.4135,1.7189],"GE":[16.0816,6.3747,3.7068,3.683,2.8509,0.2516,11.4468,54.7625,2.1313],"AS":[16.6723,6.0701,3.4313,4.2779,2.6345,0.2647,12.9479,47.7972,2.531],"SE":[17.0006,5.8196,3.9731,4.3543,2.4098,0.2726,15.2372,43.8163,2.8409],"BR":[17.1789,5.2358,5.6377,3.9851,2.1723,16.5796,0.2609,41.4328,2.9557],"KR":[17.3555,6.7286,5.5493,3.5375,1.9384,16.5623,0.2261,39.3972,2.825],"RB":[17.1784,9.6435,5.1399,1.5292,1.7888,17.3151,0.2748,164.934,3.4873],"SR":[17.5663,9.8184,5.422,2.6694,1.5564,14.0988,0.1664,132.376,2.5064],"Y":[17.776,10.2946,5.72629,3.26588,1.4029,12.8006,0.125599,104.354,1.91213],"ZR":[17.8765,10.948,5.41732,3.65721,1.27618,11.916,0.117622,87.6627,2.06929],"NB":[17.6142,12.0144,4.04183,3.53346,1.18865,11.766,0.204785,69.7957,3.75591],"MO":[3.7025,17.2356,12.8876,3.7429,0.2772,1.0958,11.004,61.6584,4.3875],"TC":[19.1301,11.0948,4.64901,2.71263,0.864132,8.14487,21.5707,86.8472,5.40428],"RU":[19.2674,12.9182,4.86337,1.56756,0.80852,8.43467,24.7997,94.2928,5.37874],"RH":[19.2957,14.3501,4.73425,1.28918,0.751536,8.21758,25.8749,98.6062,5.328],"PD":[19.3319,15.5017,5.29537,0.605844,0.698655,7.98929,25.2052,76.8986,5.26593],"AG":[19.2808,16.6885,4.8045,1.0463,0.6446,7.4726,24.6605,99.8156,5.179],"CD":[19.2214,17.6444,4.461,1.6029,0.5946,6.9089,24.7008,87.4825,5.0694],"IN":[19.1624,18.5596,4.2948,2.0396,0.5476,6.3776,25.8499,92.8029,4.9391],"SN":[19.1889,19.1005,4.4585,2.4663,5.8303,0.5031,26.8909,83.9571,4.7821],"SB":[19.6418,19.0455,5.0371,2.6827,5.3034,0.4607,27.9074,75.2825,4.5909],"TE":[19.9644,19.0138,6.14487,2.5239,4.81742,0.420885,28.5284,70.8403,4.352],"I":[20.1472,18.9949,7.5138,2.2735,4.347,0.3814,27.766,66.8776,4.0712],"CS":[20.3892,19.1062,10.662,1.4953,3.569,0.3107,24.3879,213.904,3.3352],"BA":[20.3361,19.297,10.888,2.6959,3.216,0.2756,20.2073,167.202,2.7731],"LA":[20.578,19.599,11.3727,3.28719,2.94817,0.244475,18.7726,133.124,2.14678],"CE":[21.1671,19.7695,11.8513,3.33049,2.81219,0.226836,17.6083,127.113,1.86264],"PR":[22.044,19.6697,12.3856,2.82428,2.77393,0.222087,16.7669,143.644,2.0583],"ND":[22.6845,19.6847,12.774,2.85137,2.66248,0.210628,15.885,137.903,1.98486],"PM":[23.3405,19.6095,13.1235,2.87516,2.5627,0.202088,15.1009,132.721,2.02876],"SM":[24.0042,19.4258,13.4396,2.89604,2.47274,0.196451,14.3996,128.007,2.20963],"EU":[24.6274,19.0886,13.7603,2.9227,2.3879,0.1942,13.7546,123.174,2.5745],"GD":[25.0709,19.0798,13.8518,3.54545,2.25341,0.181951,12.9331,101.398,2.4196],"TB":[25.8976,18.2185,14.3167,2.95354,2.24256,0.196143,12.6648,115.362,3.58324],"DY":[26.507,17.6383,14.5596,2.96577,2.1802,0.202172,12.1899,111.874,4.29728],"HO":[26.9049,17.294,14.5583,3.63837,2.07051,0.19794,11.4407,92.6566,4.56796],"ER":[27.6563,16.4285,14.9779,2.98233,2.07356,0.223545,11.3604,105.703,5.92046],"TM":[28.1819,15.8851,15.1542,2.98706,2.02859,0.238849,10.9975,102.961,6.75621],"YB":[28.6641,15.4345,15.3087,2.98963,1.9889,0.257119,10.6647,100.417,7.56672],"LU":[28.9476,15.2208,15.1,3.71601,1.90182,9.98519,0.261033,84.3298,7.97628],"HF":[29.144,15.1726,14.7586,4.30013,1.83262,9.5999,0.275116,72.029,8.58154],"TA":[29.2024,15.2293,14.5135,4.76492,1.77333,9.37046,0.295977,63.3644,9.24354],"W":[29.0818,15.43,14.4327,5.11982,1.72029,9.2259,0.321703,57.056,9.8875],"RE":[28.7621,15.7189,14.5564,5.44174,1.67191,9.09227,0.3505,52.0861,10.472],"OS":[28.1894,16.155,14.9305,5.67589,1.62903,8.97948,0.382661,48.1647,11.0005],"IR":[27.3049,16.7296,15.6115,5.83377,1.59279,8.86553,0.417916,45.0011,11.4722],"PT":[27.0059,17.7639,15.7131,5.7837,1.51293,8.81174,0.424593,38.6103,11.6883],"AU":[16.8819,18.5913,25.5582,5.86,0.4611,8.6216,1.4826,36.3956,12.0658],"HG":[20.6809,19.0417,21.6575,5.9676,0.545,8.4484,1.5729,38.3246,12.6089],"TL":[27.5446,19.1584,15.538,5.52593,0.65515,8.70751,1.96347,45.8149,13.1746],"PB":[31.0617,13.0637,18.442,5.9696,0.6902,2.3576,8.618,47.2579,13.4118],"BI":[33.3689,12.951,16.5877,6.4692,0.704,2.9238,8.7937,48.0093,13.5782],"PO":[34.6726,15.4733,13.1138,7.02588,0.700999,3.55078,9.55642,47.0045,13.677],"AT":[35.3163,19.0211,9.49887,7.42518,0.68587,3.97458,11.3824,45.4715,13.7108],"RN":[35.5631,21.2816,8.0037,7.4433,0.6631,4.0691,14.0422,44.2473,13.6905],"FR":[35.9299,23.0547,12.1439,2.11253,0.646453,4.17619,23.1052,150.645,13.7247],"RA":[35.763,22.9064,12.4739,3.21097,0.616341,3.87135,19.9887,142.325,13.6211],"AC":[35.6597,23.1032,12.5977,4.08655,0.589092,3.65155,18.599,117.02,13.5266],"TH":[35.5645,23.4219,12.7473,4.80703,0.563359,3.46204,17.8309,99.1722,13.4314],"PA":[35.8847,23.2948,14.1891,4.17287,0.547751,3.41519,16.9235,105.251,13.4287],"U":[36.0228,23.4128,14.9491,4.188,0.5293,3.3253,16.0927,100.613,13.3966],"NP":[36.1874,23.5964,15.6402,4.1855,0.511929,3.25396,15.3622,97.4908,13.3573],"PU":[36.5254,23.8083,16.7707,3.47947,0.499384,3.26371,14.9455,105.98,13.3812],"AM":[36.6706,24.0992,17.3415,3.49331,0.483629,3.20647,14.3136,102.273,13.3592],"CM":[36.6488,24.4096,17.399,4.21665,0.465154,3.08997,13.4346,88.4834,13.2887],"BK":[36.7881,24.7736,17.8919,4.23284,0.451018,3.04619,12.8946,86.003,13.2754],"CF":[36.9185,25.1995,18.3317,4.24391,0.437533,3.00775,12.4044,83.7881,13.2674]};
if (typeof module !== 'undefined' && module.exports) module.exports = RF; })(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — restraint dictionaries (mmCIF chem_comp / chem_link) and link definitions.
 * Echo Life Sciences. The embedded library is derived from GeoStd (BSD licence, LBNL), see LICENSES.
 */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});

// ------------------------------------------------------------------ generic CIF tokenizer
function cifTokens(text) {
  const toks = [];
  const n = text.length;
  let i = 0, lineStart = true;
  while (i < n) {
    const ch = text[i];
    if (ch === '\n') { lineStart = true; i++; continue; }
    if (ch === ' ' || ch === '\t' || ch === '\r') { i++; lineStart = false; continue; }
    if (ch === '#') { while (i < n && text[i] !== '\n') i++; continue; }
    if (ch === ';' && lineStart) {
      const end = text.indexOf('\n;', i + 1);
      const stop = end < 0 ? n : end;
      toks.push({ v: text.slice(i + 1, stop).trim(), q: true });
      i = end < 0 ? n : end + 2; lineStart = false; continue;
    }
    lineStart = false;
    if (ch === "'" || ch === '"') {
      let j = i + 1;
      while (j < n && !(text[j] === ch && (j + 1 >= n || /\s/.test(text[j + 1])))) j++;
      toks.push({ v: text.slice(i + 1, j), q: true });
      i = j + 1; continue;
    }
    let j = i;
    while (j < n && !/\s/.test(text[j])) j++;
    toks.push({ v: text.slice(i, j), q: false });
    i = j;
  }
  return toks;
}

// returns [{name, items: {tag: value}, loops: [{tags: [...], rows: [[...]]}]}]
function parseCifBlocks(text) {
  const toks = cifTokens(text);
  const blocks = [];
  let cur = null, i = 0;
  const ensure = () => { if (!cur) { cur = { name: '', items: {}, loops: [] }; blocks.push(cur); } return cur; };
  while (i < toks.length) {
    const t = toks[i];
    if (!t.q && /^data_/i.test(t.v)) { cur = { name: t.v.slice(5), items: {}, loops: [] }; blocks.push(cur); i++; continue; }
    if (!t.q && /^loop_$/i.test(t.v)) {
      i++;
      const tags = [];
      while (i < toks.length && !toks[i].q && toks[i].v[0] === '_') { tags.push(toks[i].v.toLowerCase()); i++; }
      const vals = [];
      while (i < toks.length) {
        const u = toks[i];
        if (!u.q && (u.v[0] === '_' || /^loop_$/i.test(u.v) || /^data_/i.test(u.v) || /^save_/i.test(u.v))) break;
        vals.push(u.v); i++;
      }
      const rows = [];
      for (let k = 0; k + tags.length <= vals.length; k += tags.length) rows.push(vals.slice(k, k + tags.length));
      ensure().loops.push({ tags, rows });
      continue;
    }
    if (!t.q && t.v[0] === '_') {
      const v = toks[i + 1];
      ensure().items[t.v.toLowerCase()] = v ? v.v : '';
      i += 2; continue;
    }
    i++;
  }
  return blocks;
}
// category accessor: loop or single items → array of row objects
function cifCategory(block, cat) {
  cat = cat.toLowerCase() + '.';
  for (const L of block.loops) {
    if (L.tags.length && L.tags[0].startsWith(cat)) {
      const keys = L.tags.map((t) => t.slice(cat.length));
      return L.rows.map((r) => { const o = {}; keys.forEach((k, j) => (o[k] = r[j])); return o; });
    }
  }
  const o = {}; let any = false;
  for (const k in block.items) if (k.startsWith(cat)) { o[k.slice(cat.length)] = block.items[k]; any = true; }
  return any ? [o] : [];
}

// ------------------------------------------------------------------ chem_comp dictionaries
const num = (v) => { const f = parseFloat(v); return isFinite(f) ? f : NaN; };
function isHydrogen(el) { el = (el || '').toUpperCase(); return el === 'H' || el === 'D'; }

// Parse an mmCIF restraint file (GeoStd, CCP4 monomer library, eLBOW, AceDRG, Grade...). Returns {CODE: comp}.
function parseRestraintCif(text) {
  const blocks = parseCifBlocks(text);
  const out = {};
  for (const b of blocks) {
    const atoms = cifCategory(b, '_chem_comp_atom');
    if (!atoms.length) continue;
    const code = (atoms[0].comp_id || b.name.replace(/^comp_/, '')).toUpperCase();
    const comp = compactComp(code, b, atoms);
    if (comp) out[code] = comp;
  }
  // group/name from data_comp_list
  for (const b of blocks) for (const r of cifCategory(b, '_chem_comp')) {
    const id = (r.id || '').toUpperCase();
    if (out[id]) { out[id].group = (r.group || '').replace(/^['"]|['"]$/g, ''); out[id].name = r.name || ''; }
  }
  return out;
}
function compactComp(code, b, atomRows) {
  const names = [], els = [], idx = new Map();
  for (const a of atomRows) {
    const el = (a.type_symbol || '').toUpperCase();
    if (isHydrogen(el)) continue;
    idx.set(a.atom_id.replace(/"/g, ''), names.length);
    names.push(a.atom_id.replace(/"/g, '')); els.push(el);
  }
  const I = (n) => (n === undefined ? -1 : (idx.has(n.replace(/"/g, '')) ? idx.get(n.replace(/"/g, '')) : -1));
  const bonds = [], angles = [], tors = [], chir = [], planes = [];
  for (const r of cifCategory(b, '_chem_comp_bond')) {
    const i = I(r.atom_id_1), j = I(r.atom_id_2);
    const d = num(r.value_dist), s = num(r.value_dist_esd);
    if (i < 0 || j < 0 || !isFinite(d)) continue;
    bonds.push([i, j, d, isFinite(s) && s > 0 ? s : 0.02]);
  }
  for (const r of cifCategory(b, '_chem_comp_angle')) {
    const i = I(r.atom_id_1), j = I(r.atom_id_2), k = I(r.atom_id_3);
    const v = num(r.value_angle), s = num(r.value_angle_esd);
    if (i < 0 || j < 0 || k < 0 || !isFinite(v)) continue;
    angles.push([i, j, k, v, isFinite(s) && s > 0 ? s : 3]);
  }
  for (const r of cifCategory(b, '_chem_comp_tor')) {
    const i = I(r.atom_id_1), j = I(r.atom_id_2), k = I(r.atom_id_3), l = I(r.atom_id_4);
    const v = num(r.value_angle), s = num(r.value_angle_esd);
    let p = Math.round(num(r.period));
    if (i < 0 || j < 0 || k < 0 || l < 0 || !isFinite(v) || !(s > 0) || s > 30) continue;
    const alts = (r.alt_value_angle && r.alt_value_angle !== '.' && r.alt_value_angle !== '?') ? r.alt_value_angle.split(',').map(Number).filter(isFinite) : [];
    // symmetric terminal groups (carboxylates, guanidinium): naming of the two equivalent atoms is arbitrary
    const last = (r.atom_id_4 || '').replace(/"/g, '');
    if (((code === 'ASP' && last === 'OD1') || (code === 'GLU' && last === 'OE1') || (code === 'ARG' && last === 'NH1')) && p === 1) p = 2;
    tors.push([i, j, k, l, v, s, isFinite(p) ? p : 0, alts]);
  }
  for (const r of cifCategory(b, '_chem_comp_chir')) {
    const c = I(r.atom_id_centre), a1 = I(r.atom_id_1), a2 = I(r.atom_id_2), a3 = I(r.atom_id_3);
    const sg = (r.volume_sign || '').toLowerCase();
    if (c < 0 || a1 < 0 || a2 < 0 || a3 < 0 || sg.startsWith('both')) continue;
    chir.push([c, a1, a2, a3, sg.startsWith('neg') ? -1 : 1]);
  }
  // CCD-style entries (bond orders and ideal coordinates, no restraint values): derive restraints from the ideal geometry
  if (!bonds.length && !angles.length) deriveFromIdeal(b, atomRows, idx, names, bonds, angles, chir, planes);
  const pl = new Map();
  for (const r of cifCategory(b, '_chem_comp_plane_atom')) {
    const i = I(r.atom_id); if (i < 0) continue;
    if (!pl.has(r.plane_id)) pl.set(r.plane_id, { atoms: [], esd: num(r.dist_esd) || 0.02 });
    pl.get(r.plane_id).atoms.push(i);
  }
  for (const p of pl.values()) if (p.atoms.length >= 4) planes.push([p.atoms, p.esd]);
  // ideal chiral volumes from bond lengths and angles
  const bondLen = (i, j) => { for (const x of bonds) if ((x[0] === i && x[1] === j) || (x[0] === j && x[1] === i)) return x[2]; return 1.5; };
  const angVal = (i, c, j) => { for (const x of angles) if (x[1] === c && ((x[0] === i && x[2] === j) || (x[0] === j && x[2] === i))) return x[3]; return 109.5; };
  for (const x of chir) {
    const [c, a1, a2, a3, sg] = x;
    const l1 = bondLen(c, a1), l2 = bondLen(c, a2), l3 = bondLen(c, a3);
    const ca = Math.cos(angVal(a2, c, a3) * Math.PI / 180), cb = Math.cos(angVal(a1, c, a3) * Math.PI / 180), cg = Math.cos(angVal(a1, c, a2) * Math.PI / 180);
    const v = l1 * l2 * l3 * Math.sqrt(Math.max(0, 1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg));
    x[4] = sg * v;
  }
  // rotamer library (Phenix/GeoStd phil string): chi definitions and rotamers with frequencies
  let rot = null;
  for (const r of cifCategory(b, '_chem_comp_rotamer_info')) {
    const txt = r.phil_str || '';
    const ids = ((/tor_ids\s*=\s*([^\n]*)/.exec(txt) || [])[1] || '').trim().split(/\s+/).filter(Boolean);
    const def = {};
    for (const m of txt.matchAll(/tor_atom_ids\s*=\s*(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)/g)) def[m[1]] = [m[2], m[3], m[4], m[5]].map((x) => I(x));
    const chiIdx = ids.map((id, k) => (/^chi/.test(id) && def[id] && def[id].every((q) => q >= 0) ? k : -1)).filter((k) => k >= 0);
    if (!chiIdx.length) continue;
    const list = [];
    for (const m of txt.matchAll(/rotamer\s*\{([^}]*)\}/g)) {
      const id = (/id\s*=\s*(\S+)/.exec(m[1]) || [])[1];
      const fr = Number((/frequency\s*=\s*([0-9.eE+-]+)/.exec(m[1]) || [])[1]);
      const ang = ((/angles\s*=\s*([^\n]*)/.exec(m[1]) || [])[1] || '').trim().split(/\s+/).map(Number);
      if (id) list.push([id, isFinite(fr) ? fr : 0, chiIdx.map((k) => ang[k])]);
    }
    list.sort((x, y) => y[1] - x[1]);
    rot = { chi: chiIdx.map((k) => def[ids[k]]), list };
  }
  return { code, atoms: names, el: els, bonds, angles, tors, chir, planes, rot };
}

function deriveFromIdeal(b, atomRows, idx, names, bonds, angles, chir, planes) {
  const xyz = new Map();
  for (const a of atomRows) {
    const id = a.atom_id.replace(/"/g, '');
    if (!idx.has(id)) continue;
    let p = [num(a.pdbx_model_cartn_x_ideal), num(a.pdbx_model_cartn_y_ideal), num(a.pdbx_model_cartn_z_ideal)];
    if (!p.every(isFinite)) p = [num(a.model_cartn_x), num(a.model_cartn_y), num(a.model_cartn_z)];
    if (!p.every(isFinite)) p = [num(a.x), num(a.y), num(a.z)];
    if (p.every(isFinite)) xyz.set(idx.get(id), { p, stereo: (a.pdbx_stereo_config || 'N').toUpperCase(), arom: (a.pdbx_aromatic_flag || 'N').toUpperCase() === 'Y' });
  }
  if (xyz.size < 2) return;
  const d = (i, j) => { const p = xyz.get(i).p, q = xyz.get(j).p; return Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]); };
  const nb = new Map();
  const aromB = [];
  for (const r of cifCategory(b, '_chem_comp_bond')) {
    const i = idx.has((r.atom_id_1 || '').replace(/"/g, '')) ? idx.get(r.atom_id_1.replace(/"/g, '')) : -1;
    const j = idx.has((r.atom_id_2 || '').replace(/"/g, '')) ? idx.get(r.atom_id_2.replace(/"/g, '')) : -1;
    if (i < 0 || j < 0 || !xyz.has(i) || !xyz.has(j)) continue;
    bonds.push([i, j, d(i, j), 0.02]);
    if (!nb.has(i)) nb.set(i, []); if (!nb.has(j)) nb.set(j, []);
    nb.get(i).push(j); nb.get(j).push(i);
    if ((r.pdbx_aromatic_flag || '').toUpperCase() === 'Y' || /^(arom|DOUB|AROM)/i.test(r.value_order || '')) aromB.push([i, j]);
  }
  for (const [c, list] of nb) {
    for (let a = 0; a < list.length; a++) for (let e = a + 1; e < list.length; e++) {
      const i = list[a], k = list[e], P = xyz.get(c).p, A = xyz.get(i).p, K = xyz.get(k).p;
      const u = [A[0] - P[0], A[1] - P[1], A[2] - P[2]], v = [K[0] - P[0], K[1] - P[1], K[2] - P[2]];
      const cs = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (Math.hypot(...u) * Math.hypot(...v));
      angles.push([i, c, k, Math.acos(Math.max(-1, Math.min(1, cs))) * 180 / Math.PI, 3.0]);
    }
    const info = xyz.get(c);
    if ((info.stereo === 'R' || info.stereo === 'S') && list.length >= 3) {
      const [a1, a2, a3] = list;
      const P = info.p, q = (i) => xyz.get(i).p.map((v, k) => v - P[k]);
      const x = q(a1), y = q(a2), z = q(a3);
      const V = x[0] * (y[1] * z[2] - y[2] * z[1]) + x[1] * (y[2] * z[0] - y[0] * z[2]) + x[2] * (y[0] * z[1] - y[1] * z[0]);
      chir.push([c, a1, a2, a3, Math.sign(V) || 1]);
    }
  }
  // planes: connected groups of double/aromatic bonds plus their first neighbours
  const parent = new Map();
  const find = (x) => { while (parent.get(x) !== x) x = parent.get(x); return x; };
  for (const [i, j] of aromB) { if (!parent.has(i)) parent.set(i, i); if (!parent.has(j)) parent.set(j, j); parent.set(find(i), find(j)); }
  const groups = new Map();
  for (const x of parent.keys()) { const r = find(x); if (!groups.has(r)) groups.set(r, new Set()); groups.get(r).add(x); }
  for (const g of groups.values()) {
    const all = new Set(g);
    for (const x of g) for (const y of nb.get(x) || []) all.add(y);
    if (all.size >= 4) {
      // keep only if the ideal coordinates are actually planar
      const ids = Array.from(all), pts = ids.map((i) => xyz.get(i).p);
      const c = [0, 1, 2].map((k) => pts.reduce((s, p) => s + p[k], 0) / pts.length);
      const C = [0, 0, 0, 0, 0, 0, 0, 0, 0];
      for (const p of pts) { const v = [p[0] - c[0], p[1] - c[1], p[2] - c[2]]; for (let r = 0; r < 3; r++) for (let s = 0; s < 3; s++) C[r * 3 + s] += v[r] * v[s]; }
      const ev = RF.eigSym3 ? RF.eigSym3(C).values[0] : 0;
      if (Math.sqrt(Math.max(0, ev) / pts.length) < 0.08) planes.push([ids, 0.02]);
    }
  }
}

// ------------------------------------------------------------------ links between residues
// Engh & Huber (1991) values as used by the CCP4/Phenix TRANS/CIS/PTRANS links; disulfide; nucleic-acid backbone.
const LINKS = {
  TRANS: { bonds: [[1, 'C', 2, 'N', 1.329, 0.014]],
    angles: [[1, 'CA', 1, 'C', 2, 'N', 116.2, 2.0], [1, 'O', 1, 'C', 2, 'N', 123.0, 1.6], [1, 'C', 2, 'N', 2, 'CA', 121.7, 1.8]],
    tors: [[1, 'CA', 1, 'C', 2, 'N', 2, 'CA', 180, 5, 0]],
    planes: [[[[1, 'CA'], [1, 'C'], [1, 'O'], [2, 'N']], 0.02], [[[1, 'C'], [2, 'N'], [2, 'CA']], 0.02]] },
  CIS: { bonds: [[1, 'C', 2, 'N', 1.329, 0.014]],
    angles: [[1, 'CA', 1, 'C', 2, 'N', 116.2, 2.0], [1, 'O', 1, 'C', 2, 'N', 123.0, 1.6], [1, 'C', 2, 'N', 2, 'CA', 121.7, 1.8]],
    tors: [[1, 'CA', 1, 'C', 2, 'N', 2, 'CA', 0, 5, 0]],
    planes: [[[[1, 'CA'], [1, 'C'], [1, 'O'], [2, 'N']], 0.02]] },
  PTRANS: { bonds: [[1, 'C', 2, 'N', 1.341, 0.016]],
    angles: [[1, 'CA', 1, 'C', 2, 'N', 116.9, 1.5], [1, 'O', 1, 'C', 2, 'N', 122.0, 1.4], [1, 'C', 2, 'N', 2, 'CA', 119.3, 1.5], [1, 'C', 2, 'N', 2, 'CD', 128.4, 2.1]],
    tors: [[1, 'CA', 1, 'C', 2, 'N', 2, 'CA', 180, 5, 0]],
    planes: [[[[1, 'CA'], [1, 'C'], [1, 'O'], [2, 'N']], 0.02], [[[1, 'C'], [2, 'N'], [2, 'CA'], [2, 'CD']], 0.02]] },
  PCIS: { bonds: [[1, 'C', 2, 'N', 1.341, 0.016]],
    angles: [[1, 'CA', 1, 'C', 2, 'N', 116.9, 1.5], [1, 'O', 1, 'C', 2, 'N', 122.0, 1.4], [1, 'C', 2, 'N', 2, 'CA', 119.3, 1.5], [1, 'C', 2, 'N', 2, 'CD', 128.4, 2.1]],
    tors: [[1, 'CA', 1, 'C', 2, 'N', 2, 'CA', 0, 5, 0]],
    planes: [[[[1, 'CA'], [1, 'C'], [1, 'O'], [2, 'N']], 0.02], [[[1, 'C'], [2, 'N'], [2, 'CA'], [2, 'CD']], 0.02]] },
  SS: { bonds: [[1, 'SG', 2, 'SG', 2.031, 0.020]],
    angles: [[1, 'CB', 1, 'SG', 2, 'SG', 104.2, 2.1], [1, 'SG', 2, 'SG', 2, 'CB', 104.2, 2.1]], tors: [], planes: [] },
  NA: { bonds: [[1, "O3'", 2, 'P', 1.607, 0.015]],
    angles: [[1, "C3'", 1, "O3'", 2, 'P', 119.7, 1.2], [1, "O3'", 2, 'P', 2, "O5'", 104.0, 1.9], [1, "O3'", 2, 'P', 2, 'OP1', 108.3, 3.2], [1, "O3'", 2, 'P', 2, 'OP2', 108.3, 3.2]],
    tors: [], planes: [] },
};

// compact library entry (same layout as RF.LIB) from a parsed chem_comp
function toLibEntry(c) {
  return { g: c.group || '', a: c.atoms, e: c.el, b: c.bonds, n: c.angles,
    t: c.tors.map((x) => (x[7] && x[7].length ? x.slice(0, 8) : x.slice(0, 7))), c: c.chir, p: c.planes };
}
function parseUserDictionary(text) {
  const d = parseRestraintCif(text), out = {};
  for (const k in d) out[k] = toLibEntry(d[k]);
  return out;
}
RF.toLibEntry = toLibEntry;
RF.parseUserDictionary = parseUserDictionary;
RF.cifTokens = cifTokens;
RF.parseCifBlocks = parseCifBlocks;
RF.cifCategory = cifCategory;
RF.parseRestraintCif = parseRestraintCif;
RF.LINKS = LINKS;
RF.isHydrogen = isHydrogen;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Restraint library for Sextant Refine, derived from GeoStd (https://github.com/phenix-project/geostd).
 * GeoStd Copyright (c) 2009, The Regents of the University of California, through Lawrence Berkeley National Laboratory.
 * Redistributed under the GeoStd BSD licence (see LICENSES in the About panel). Hydrogens removed, values rounded.
 * Format per residue: g group, a atom names, e elements, b bonds [i,j,d,esd], n angles [i,j,k,deg,esd],
 * t torsions [i,j,k,l,deg,esd,period], c chiral [centre,a1,a2,a3,signed ideal volume], p planes [[atoms],esd]. */
(function (root) { const RF = root.RF || (root.RF = {}); RF.LIB = {"ALA":{"g":"L-peptide","a":["N","CA","CB","C","O"],"e":["N","C","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.521,0.033],[1,3,1.525,0.021],[3,4,1.231,0.02]],"n":[[2,1,3,110.5,1.5],[0,1,2,110.4,1.5],[0,1,3,111,2.8],[1,3,4,120.8,1.7]],"t":[],"c":[[1,0,2,3,-2.485]],"p":[]},"ARG":{"g":"L-peptide","a":["N","CA","CB","CG","CD","NE","CZ","NH1","NH2","C","O"],"e":["N","C","C","C","C","N","C","N","N","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.52,0.03],[3,4,1.52,0.03],[4,5,1.458,0.014],[5,6,1.326,0.011],[6,7,1.323,0.014],[6,8,1.33,0.013],[1,9,1.525,0.021],[9,10,1.231,0.02]],"n":[[2,1,9,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,114.1,2],[2,3,4,111.3,2.3],[3,4,5,112,2.2],[4,5,6,124.4,1.4],[7,6,8,119.3,1.3],[5,6,7,121.5,1],[5,6,8,119.2,0.9],[0,1,9,111,2.8],[1,9,10,120.8,1.7]],"t":[[0,1,2,3,60,15,3],[1,2,3,4,60,15,3],[2,3,4,5,180,15,3],[3,4,5,6,90,15,2,[180]],[4,5,6,7,0,10,2]],"c":[[1,0,2,9,-2.51]],"p":[[[4,5,6,7,8],0.095]],"r":{"chi":[[0,1,2,3],[1,2,3,4],[2,3,4,5],[3,4,5,6]],"list":[["mtt180",0.0994,[-67.4,179.9,-179.1,177.1]],["mtt-85",0.0612,[-67,-178.6,-176.2,-88.8]],["mtm-85",0.0612,[-68.3,-171.7,-63.9,-88.1]],["mtp180",0.0539,[-66.4,179,66.4,-171.6]],["mtt90",0.053,[-67.7,179.9,178.9,90.6]],["mtm180",0.0518,[-66.4,179,-67.4,172.9]],["ttt180",0.0506,[-176.2,176.5,178.5,179.2]],["ttp80",0.0411,[-177.4,179.6,63,82.9]],["mtp85",0.0401,[-66.3,177.8,64.6,87.7]],["ttp-170",0.0326,[-175.4,179.4,66.9,-171]],["ttm-80",0.0323,[-174.1,179.3,-64.7,-84.5]],["mmt-90",0.0307,[-63.8,-69,-175.2,-91]],["ttt-90",0.0296,[-176.8,177.8,-178.3,-89.6]],["ttm170",0.0284,[-177.3,176.9,-67.8,171.2]],["mmt180",0.026,[-61.9,-68.4,-177,-176.3]],["ttt90",0.0225,[-176.2,176.1,176.5,86.7]],["mmm-85",0.0219,[-63.5,-67.6,-60.7,-86.2]],["mmm160",0.0207,[-61.8,-66.2,-64.2,163.2]],["tpt170",0.018,[-178.8,66.3,178,171.4]],["ptt90",0.0176,[64.9,178.8,176.6,87.6]],["ptt180",0.0175,[65.3,-177.5,-179.8,179.2]],["mtm110",0.0169,[-68.1,-177,-68.9,112.9]],["ttm110",0.0156,[-175.3,178.6,-64.3,112.8]],["ptt-90",0.0155,[66.3,-175.1,-176.5,-87.1]],["tpt90",0.0142,[178.9,65.7,178.6,86.3]],["ttp-110",0.0136,[-174.7,177.2,64.6,-113.5]],["mmt90",0.0123,[-60.7,-68.4,179.4,90]],["ptm160",0.0109,[63.5,-179.1,-67.1,165.3]],["tpp-160",0.0106,[178.9,65.6,65.3,-167.7]],["mtp-110",0.0104,[-65.1,179.1,66.4,-109.6]],["ptp-170",0.0083,[67.4,-175.6,68.2,-172.3]],["tpp80",0.0079,[-177.8,65.2,59.8,84.2]],["tpt-90",0.0077,[179.3,67.1,-179.7,-89.4]],["mpt180",0.0053,[-84.6,69.3,173.6,174.4]],["ptp90",0.0048,[65.2,178.8,64,87.9]],["ptm-80",0.0047,[65.4,-178.5,-66,-84.5]],["mmp80",0.0036,[-62.5,-75.1,74.4,77.8]],["mmp-170",0.0026,[-64.1,-65.5,85.9,-167]],["tpm170",0.0024,[178.3,70.4,-85.3,171.7]],["tmt170",0.0023,[-173.9,-91.3,-173.5,-171]],["tmm160",0.002,[-172.2,-90.1,-61.3,163.8]],["mpt-90",0.0019,[-78.8,74.7,177.7,-87.8]],["ptp-110",0.0017,[67.6,-179.7,64.8,-108.3]],["tmm-80",0.0016,[-174.3,-86.4,-56.4,-82.1]],["ppt170",0.0013,[59.1,87.6,173.5,173.4]],["tmt-80",0.0013,[-174.4,-92.9,-177.8,-85]],["mpp-170",0.0013,[-78.9,81.7,65.1,-166.9]],["mpt90",0.0011,[-76.1,84.7,170.2,93.4]],["mpp80",0.0011,[-76.7,81.9,58,84.6]],["pmt170",0.0009,[74,-79,-169.4,-169.4]],["pmt-80",0.0006,[81.2,-68.1,-176.9,-84.1]],["tmt90",0.0005,[-178.4,-93.6,-177.9,87]],["pmm-80",0.0004,[73.6,-76,-56.8,-81.3]],["ppt90",0.0004,[63.5,99.3,-179.9,87.3]],["tpm-80",0.0004,[-177.3,78.5,-80.4,-79.8]],["pmm150",0.0003,[75.6,-75.4,-65,152]],["ppt-90",0.0003,[61.8,90.2,177.7,-92.2]],["ppp80",0.0002,[62.2,86.6,57.2,79.7]],["pmt100",0.0001,[70.2,-90.5,-174.2,97.8]],["ppp-140",0.0001,[58.4,91.8,62.3,-143.5]]]}},"ASN":{"g":"L-peptide","a":["N","CA","CB","CG","OD1","ND2","C","O"],"e":["N","C","C","C","O","N","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.516,0.025],[3,4,1.231,0.019],[3,5,1.328,0.021],[1,6,1.525,0.021],[6,7,1.231,0.02]],"n":[[2,1,6,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,112.6,1],[4,3,5,122.6,1],[2,3,4,120.8,2],[2,3,5,116.4,1.5],[0,1,6,111,2.8],[1,6,7,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,90,20,2,[20,120,-30]]],"c":[[1,0,2,6,-2.51]],"p":[[[3,2,4,5],0.02]],"r":{"chi":[[0,1,2,3],[1,2,3,4]],"list":[["m-40",0.4895,[-69.8,-41.7]],["t0",0.2916,[-171.5,-1.5]],["p0",0.1407,[63.8,6.7]],["m110",0.074,[-63.6,114.6]],["t160",0.0011,[-161.3,163.6]]]}},"ASP":{"g":"L-peptide","a":["N","CA","CB","CG","OD1","OD2","C","O"],"e":["N","C","C","C","O","O","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.516,0.025],[3,4,1.249,0.019],[3,5,1.249,0.019],[1,6,1.525,0.021],[6,7,1.231,0.02]],"n":[[2,1,6,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,112.6,1],[4,3,5,122.9,2.4],[2,3,4,118.4,2.3],[2,3,5,118.4,2.3],[0,1,6,111,2.8],[1,6,7,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,0,20,2,[70,-30]]],"c":[[1,0,2,6,-2.51]],"p":[[[3,2,4,5],0.02]],"r":{"chi":[[0,1,2,3],[1,2,3,4]],"list":[["m-30",0.5146,[-68.8,-29.2]],["t0",0.2364,[-171.5,-1.7]],["p0",0.163,[62.9,-2.1]],["t70",0.083,[-174.2,74.2]]]}},"CYS":{"g":"L-peptide","a":["N","CA","CB","SG","C","O"],"e":["N","C","C","S","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.808,0.033],[1,4,1.525,0.021],[4,5,1.231,0.02]],"n":[[2,1,4,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,114.4,2.3],[0,1,4,111,2.8],[1,4,5,120.8,1.7]],"t":[[0,1,2,3,180,15,3]],"c":[[1,0,2,4,-2.51]],"p":[],"r":{"chi":[[0,1,2,3]],"list":[["m",0.5573,[-65.4]],["t",0.2633,[-177.6]],["p",0.1767,[64.5]]]}},"GLN":{"g":"L-peptide","a":["N","CA","CB","CG","CD","OE1","NE2","C","O"],"e":["N","C","C","C","C","O","N","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.52,0.03],[3,4,1.516,0.025],[4,5,1.231,0.019],[4,6,1.328,0.021],[1,7,1.525,0.021],[7,8,1.231,0.02]],"n":[[2,1,7,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,114.1,2],[2,3,4,112.6,1.7],[5,4,6,122.6,1],[3,4,5,120.8,2],[3,4,6,116.4,1.5],[0,1,7,111,2.8],[1,7,8,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,180,15,3],[2,3,4,5,0,30,2]],"c":[[1,0,2,7,-2.51]],"p":[[[4,3,5,6],0.02]],"r":{"chi":[[0,1,2,3],[1,2,3,4],[2,3,4,5]],"list":[["mt0",0.3871,[-66.6,179.2,-3.6]],["tt0",0.1863,[-176.3,177.6,2]],["mm-40",0.1604,[-63.7,-66,-38.7]],["tp40",0.0978,[-176.8,66.4,41.1]],["pt0",0.0506,[64.9,-177.5,-2.8]],["mp10",0.0328,[-66.5,81.8,17.3]],["mm110",0.0307,[-65.1,-62.5,109.3]],["tm-30",0.0149,[-172,-85.6,-29.4]],["tp-100",0.0144,[-177,62.1,-104.7]],["pm20",0.0133,[69.6,-84.4,16.6]],["pp30",0.0049,[63,83.8,29.8]],["mp-120",0.0023,[-72.5,69.3,-119.6]],["tm130",0.0015,[-171.7,-75.9,127.2]]]}},"GLU":{"g":"L-peptide","a":["N","CA","CB","CG","CD","OE1","OE2","C","O"],"e":["N","C","C","C","C","O","O","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.52,0.03],[3,4,1.516,0.025],[4,5,1.249,0.019],[4,6,1.249,0.019],[1,7,1.525,0.021],[7,8,1.231,0.02]],"n":[[2,1,7,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,114.1,2],[2,3,4,112.6,1.7],[5,4,6,122.9,2.4],[3,4,5,118.4,2.3],[3,4,6,118.4,2.3],[0,1,7,111,2.8],[1,7,8,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,180,15,3],[2,3,4,5,0,30,2]],"c":[[1,0,2,7,-2.51]],"p":[[[4,3,5,6],0.02]],"r":{"chi":[[0,1,2,3],[1,2,3,4],[2,3,4,5]],"list":[["mt-10",0.3654,[-67,179.2,-6.6]],["tt0",0.2369,[-176.7,177.9,1.1]],["mm-30",0.1578,[-66,-66.5,-31.7]],["tp30",0.0808,[-178.2,65,25.8]],["mp0",0.0638,[-66.9,82.5,3.3]],["pt0",0.0489,[65.4,-177.3,1.2]],["pm20",0.0258,[69,-84.7,15.8]],["tm-30",0.0149,[-170.3,-83.4,-28.7]],["pp20",0.0028,[61.3,85.6,19.7]]]}},"GLY":{"g":"L-peptide","a":["N","CA","C","O"],"e":["N","C","C","O"],"b":[[0,1,1.451,0.016],[1,2,1.516,0.018],[2,3,1.231,0.02]],"n":[[0,1,2,113.3,2.9],[1,2,3,120.8,2.1]],"t":[],"c":[],"p":[]},"HIS":{"g":"L-peptide","a":["N","CA","CB","CG","ND1","CE1","NE2","CD2","C","O"],"e":["N","C","C","C","N","C","N","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.497,0.014],[3,7,1.354,0.011],[3,4,1.378,0.011],[4,5,1.321,0.01],[5,6,1.321,0.01],[6,7,1.374,0.011],[1,8,1.525,0.021],[8,9,1.231,0.02]],"n":[[2,1,8,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,113.8,1],[2,3,7,131.2,1.3],[4,3,7,106.1,1],[2,3,4,122.7,1.5],[3,4,5,109.3,1.7],[4,5,6,108.4,1],[5,6,7,109,1],[3,7,6,107.2,1],[0,1,8,111,2.8],[1,8,9,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,180,30,2,[60,-90]]],"c":[[1,0,2,8,-2.51]],"p":[[[2,3,4,5,7,6],0.02]],"r":{"chi":[[0,1,2,3],[1,2,3,4]],"list":[["m-70",0.3187,[-64.5,-75.2]],["t70",0.17,[-178.4,73.9]],["m90",0.1309,[-65.7,88.5]],["t-90",0.1186,[-173.5,-86.8]],["m170",0.0905,[-68,171]],["p-80",0.074,[64.8,-80.8]],["p90",0.0498,[62.5,86.6]],["t-170",0.0448,[-173.3,-167.1]]]}},"ILE":{"g":"L-peptide","a":["N","CA","CB","CG1","CD1","CG2","C","O"],"e":["N","C","C","C","C","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.54,0.027],[2,3,1.53,0.02],[3,4,1.513,0.039],[2,5,1.521,0.033],[1,6,1.525,0.021],[6,7,1.231,0.02]],"n":[[2,1,6,111.6,2],[0,1,2,111.5,1.7],[3,2,5,110.7,3],[1,2,3,110.4,1.7],[2,3,4,113.8,2.1],[1,2,5,110.5,1.7],[0,1,6,111,2.8],[1,6,7,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,180,15,3]],"c":[[1,0,2,6,-2.433],[2,1,3,5,2.645]],"p":[],"r":{"chi":[[0,1,2,3],[1,2,3,4]],"list":[["mt",0.6203,[-63,169.2]],["mm",0.1571,[-59,-61.1]],["pt",0.123,[62.1,170.3]],["tt",0.058,[-169.6,166.6]],["tp",0.0263,[-167.3,65.8]],["mp",0.0087,[-62.7,88.7]],["pp",0.0035,[57.9,84.3]]]}},"LEU":{"g":"L-peptide","a":["N","CA","CB","CG","CD1","CD2","C","O"],"e":["N","C","C","C","C","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.53,0.02],[3,4,1.521,0.033],[3,5,1.521,0.033],[1,6,1.525,0.021],[6,7,1.231,0.02]],"n":[[2,1,6,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,116.3,3.5],[4,3,5,110.8,2.2],[2,3,4,110.7,3],[2,3,5,110.7,3],[0,1,6,111,2.8],[1,6,7,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,180,15,3]],"c":[[1,0,2,6,-2.51],[3,2,4,5,-2.59]],"p":[],"r":{"chi":[[0,1,2,3],[1,2,3,4]],"list":[["mt",0.6448,[-65.8,174.3]],["tp",0.3017,[-177.3,62.6]],["mp",0.0235,[-77.4,71.5]],["tt",0.0137,[-172.5,153.4]],["pp",0.0045,[61.4,83.1]],["mm",0.0042,[-82.8,-63.9]],["pt",0.0033,[72.7,164.8]],["tm",0.0013,[-171.8,-75]]]}},"LYS":{"g":"L-peptide","a":["N","CA","CB","CG","CD","CE","NZ","C","O"],"e":["N","C","C","C","C","C","N","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.52,0.03],[3,4,1.52,0.03],[4,5,1.52,0.03],[5,6,1.489,0.03],[1,7,1.525,0.021],[7,8,1.231,0.02]],"n":[[2,1,7,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,114.1,2],[2,3,4,111.3,2.3],[3,4,5,111.3,2.3],[4,5,6,111.9,3.2],[0,1,7,111,2.8],[1,7,8,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,180,15,3],[2,3,4,5,180,15,3],[3,4,5,6,180,15,3]],"c":[[1,0,2,7,-2.51]],"p":[],"r":{"chi":[[0,1,2,3],[1,2,3,4],[2,3,4,5],[3,4,5,6]],"list":[["mttt",0.2473,[-67.7,-178.8,-179.1,179.5]],["tttt",0.144,[-175.5,176.6,179.7,-179.9]],["mmtt",0.0898,[-61.7,-67.2,-176.8,-178.2]],["mttm",0.0531,[-66.9,-177.8,-176.7,-67.4]],["mttp",0.0404,[-65.9,-179.4,176.3,66.7]],["pttt",0.0399,[65.4,-178.1,-179.3,-179.7]],["mtpt",0.0386,[-69.2,174.2,70.5,175.2]],["mtmt",0.0382,[-66.8,-173.3,-73.7,-175.4]],["tttp",0.0351,[-177.6,175.4,173.9,65.9]],["tptt",0.0349,[-178.9,69.1,175.6,177.2]],["tttm",0.0332,[-176.4,177.8,-176.2,-67.4]],["ttpt",0.0254,[-178.3,174.6,73,175.1]],["mmtm",0.0208,[-60.2,-65.6,-173.1,-68.9]],["ttmt",0.0196,[-174.6,-177.3,-73.5,-175.1]],["mmmt",0.0161,[-62.7,-64.1,-70.7,-176.8]],["mmtp",0.0135,[-61.5,-68.6,179.7,67.9]],["mtmm",0.0122,[-63.9,-177.2,-70.4,-66]],["tptp",0.0118,[-179.9,67.4,173.6,66.2]],["mtpp",0.0113,[-68.5,177,70.5,67.7]],["pttm",0.0078,[64.3,-177.6,-178.9,-67.1]],["tppt",0.0078,[-178.2,63.5,69.5,177.4]],["pttp",0.0069,[67.6,-179.1,178.3,66.7]],["ttpp",0.0064,[-178.4,174.1,71.6,68.2]],["ttmm",0.0058,[-174.1,179.7,-71,-67]],["tptm",0.0055,[-177.9,67.2,-179.4,-66.2]],["ptmt",0.0053,[66.7,-175.9,-71.4,-175.8]],["ptpt",0.0044,[64.8,179.1,73,174.5]],["mptt",0.0038,[-79.9,73,176.1,175.1]],["ptpp",0.0026,[65.3,178.4,72,66]],["mmmm",0.0025,[-61.4,-61.8,-66.9,-64.7]],["ptmm",0.0023,[66.6,-177.9,-69.6,-66.1]],["tmtt",0.0023,[-172.7,-91.1,-176.9,-178.5]],["tppp",0.001,[-177.9,62.3,65.5,67.9]],["tmmt",0.0009,[-179.2,-93.4,-70.4,-179.5]],["mmpt",0.0009,[-60.4,-70.6,93.6,175.5]],["mppt",0.0009,[-82.6,73.5,69.2,177.4]],["pptt",0.0007,[64.2,89.9,175.6,179.1]],["mptp",0.0007,[-74.9,86.6,171.6,65.2]],["mtpm",0.0006,[-70.3,174.8,90.6,-70]],["tmtm",0.0005,[-172.2,-90.5,-172.5,-64.9]],["mptm",0.0004,[-91.7,61.2,-173.7,-61]],["pmtt",0.0003,[73.2,-74.1,-168,-174.6]],["tmtp",0.0003,[-176.6,-98,-178.4,65.1]],["ttmp",0.0003,[-174.2,-179.4,-95.7,76.7]],["mtmp",0.0003,[-67.5,-175.8,-95.8,73.5]],["tmmm",0.0002,[-177.5,-81.8,-63.1,-64.5]],["pmmt",0.0001,[77.9,-73.7,-71.4,179.1]],["ttpm",0.0001,[-176.9,175.3,87.1,-84.4]]]}},"MET":{"g":"L-peptide","a":["N","CA","CB","CG","SD","CE","C","O"],"e":["N","C","C","C","S","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.52,0.03],[3,4,1.803,0.025],[4,5,1.791,0.025],[1,6,1.525,0.021],[6,7,1.231,0.02]],"n":[[2,1,6,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,114.1,2],[2,3,4,112.7,3],[3,4,5,100.9,2.2],[0,1,6,111,2.8],[1,6,7,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,180,15,3],[2,3,4,5,180,15,3]],"c":[[1,0,2,6,-2.51]],"p":[],"r":{"chi":[[0,1,2,3],[1,2,3,4],[2,3,4,5]],"list":[["mmm",0.1992,[-65.6,-61,-69.2]],["mtp",0.1694,[-66.6,177.1,70.5]],["mtm",0.1097,[-66.4,-177.8,-74]],["mtt",0.0916,[-67.2,179.7,-176.8]],["ttp",0.0745,[-177.8,179.1,71.8]],["tpp",0.0669,[-175,63.6,72.4]],["ttm",0.0654,[-175,179.6,-71.9]],["mmt",0.0362,[-65,-63.8,172.2]],["ttt",0.034,[-176.7,176.8,176.5]],["mmp",0.0306,[-65.2,-61.6,102.2]],["ptp",0.0246,[64.5,-176.4,73.2]],["tpt",0.0237,[-173.5,65.8,-156.3]],["ptm",0.0227,[64.9,179.4,-72.1]],["tmm",0.0165,[-177.3,-81.7,-72.2]],["ptt",0.0155,[65.4,-178.2,179.4]],["mpp",0.0044,[-76.6,73.2,74]],["ppp",0.0029,[61.2,79,70.7]],["pmm",0.0024,[72.6,-68.7,-68.9]],["tmt",0.002,[-179.1,-85.9,173.7]],["mpt",0.002,[-69.6,74,167.4]],["pp-130",0.0015,[64.3,82.3,-154.2]],["mpm",0.0008,[-77.2,64,-101.8]],["pmt",0.0004,[71.3,-74.7,-162.3]]]}},"PHE":{"g":"L-peptide","a":["N","CA","CB","CG","CD1","CE1","CZ","CE2","CD2","C","O"],"e":["N","C","C","C","C","C","C","C","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.502,0.023],[3,8,1.384,0.021],[3,4,1.384,0.021],[4,5,1.382,0.03],[5,6,1.382,0.03],[6,7,1.382,0.03],[7,8,1.382,0.03],[1,9,1.525,0.021],[9,10,1.231,0.02]],"n":[[2,1,9,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,113.8,1],[2,3,8,120.7,1.7],[4,3,8,118.6,1.5],[2,3,4,120.7,1.7],[3,4,5,120.7,1.7],[3,8,7,120.7,1.7],[4,5,6,120,1.8],[5,6,7,120,1.8],[6,7,8,120,1.8],[0,1,9,111,2.8],[1,9,10,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,90,20,2,[160,-20]]],"c":[[1,0,2,9,-2.51]],"p":[[[2,3,4,5,6,7,8],0.02]],"r":{"chi":[[0,1,2,3],[1,2,3,4]],"list":[["m-80",0.4735,[-66.8,-80.6]],["t80",0.3429,[-178.3,75.8]],["p90",0.1119,[63.6,-89.7]],["m-10",0.0688,[-68.1,-14.7]]]}},"PRO":{"g":"L-peptide","a":["N","CA","CB","CG","CD","C","O"],"e":["N","C","C","C","C","C","O"],"b":[[0,1,1.466,0.015],[1,2,1.53,0.02],[2,3,1.492,0.05],[3,4,1.503,0.034],[4,0,1.473,0.014],[1,5,1.525,0.021],[5,6,1.231,0.02]],"n":[[1,0,4,112,1.4],[2,1,5,110.1,1.9],[0,1,2,103,1.1],[1,2,3,104.5,1.9],[2,3,4,106.1,3.2],[0,4,3,103.2,1.5],[0,1,5,112.1,2.5],[1,5,6,119,3]],"t":[[0,1,2,3,-30,20,1,[30]],[1,2,3,4,38,20,1,[-38]],[2,3,4,0,-30,15,1,[30]]],"c":[[1,0,2,5,-2.718]],"p":[],"r":{"chi":[[0,1,2,3],[1,2,3,4]],"list":[["Cg_exo",0.5057,[-24.6,35.6]],["Cg_endo",0.491,[26.9,-34.5]]]}},"SER":{"g":"L-peptide","a":["N","CA","CB","OG","C","O"],"e":["N","C","C","O","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.417,0.02],[1,4,1.525,0.021],[4,5,1.231,0.02]],"n":[[2,1,4,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,111.1,2],[0,1,4,111,2.8],[1,4,5,120.8,1.7]],"t":[[0,1,2,3,180,15,3]],"c":[[1,0,2,4,-2.51]],"p":[],"r":{"chi":[[0,1,2,3]],"list":[["p",0.4848,[65.9]],["m",0.2828,[-64]],["t",0.2294,[178.6]]]}},"THR":{"g":"L-peptide","a":["N","CA","CB","OG1","CG2","C","O"],"e":["N","C","C","O","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.54,0.027],[2,3,1.433,0.016],[2,4,1.521,0.033],[1,5,1.525,0.021],[5,6,1.231,0.02]],"n":[[2,1,5,109.1,2.2],[0,1,2,111.5,1.7],[3,2,4,109.3,2],[1,2,3,109.6,1.5],[1,2,4,110.5,1.7],[0,1,5,111,2.8],[1,5,6,120.8,1.7]],"t":[[0,1,2,3,180,15,3]],"c":[[1,0,2,5,-2.526],[2,1,3,4,2.552]],"p":[],"r":{"chi":[[0,1,2,3]],"list":[["p",0.4812,[61.4]],["m",0.4461,[-60.1]],["t",0.0696,[-172.7]]]}},"TRP":{"g":"L-peptide","a":["N","CA","CB","CG","CD1","NE1","CE2","CD2","CE3","CZ3","CH2","CZ2","C","O"],"e":["N","C","C","C","C","N","C","C","C","C","C","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.498,0.031],[3,7,1.433,0.018],[3,4,1.365,0.025],[4,5,1.374,0.021],[5,6,1.37,0.011],[6,11,1.394,0.021],[6,7,1.409,0.017],[7,8,1.398,0.016],[8,9,1.382,0.03],[9,10,1.4,0.025],[10,11,1.368,0.019],[1,12,1.525,0.021],[12,13,1.231,0.02]],"n":[[2,1,12,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,113.6,1.9],[2,3,7,126.8,1.4],[4,3,7,106.3,1.6],[2,3,4,126.9,1.5],[3,4,5,110.2,1.3],[4,5,6,108.9,1.8],[5,6,11,130.1,1.5],[7,6,11,122.4,1],[5,6,7,107.4,1.3],[6,7,8,118.8,1],[6,7,3,107.2,1.2],[3,7,8,133.9,1],[7,8,9,118.6,1.3],[8,9,10,121.1,1.3],[9,10,11,121.5,1.3],[10,11,6,117.5,1.3],[0,1,12,111,2.8],[1,12,13,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,90,20,2,[0]]],"c":[[1,0,2,12,-2.51]],"p":[[[2,3,4,5,7,6,11,10,8,9],0.02]],"r":{"chi":[[0,1,2,3],[1,2,3,4]],"list":[["m100",0.338,[-67.4,97.3]],["t60",0.1807,[-178.7,64.8]],["t-100",0.1547,[-177.1,-102.6]],["m-10",0.1172,[-68.2,-7.5]],["p-90",0.1038,[61.8,-89.4]],["p90",0.0519,[60.3,87.8]],["m-90",0.0509,[-67.8,-89.3]]]}},"TYR":{"g":"L-peptide","a":["N","CA","CB","CG","CD1","CE1","CZ","OH","CE2","CD2","C","O"],"e":["N","C","C","C","C","C","C","O","C","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.512,0.022],[3,9,1.389,0.021],[3,4,1.389,0.021],[4,5,1.382,0.03],[5,6,1.378,0.024],[6,7,1.376,0.021],[6,8,1.378,0.024],[8,9,1.382,0.03],[1,10,1.525,0.021],[10,11,1.231,0.02]],"n":[[2,1,10,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,113.9,1.8],[2,3,9,120.8,1.5],[4,3,9,118.1,1.5],[2,3,4,120.8,1.5],[3,4,5,121.2,1.5],[3,9,8,121.2,1.5],[4,5,6,119.6,1.8],[7,6,8,119.9,3],[5,6,7,119.9,3],[5,6,8,120.3,2],[6,8,9,119.6,1.8],[0,1,10,111,2.8],[1,10,11,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,90,20,2,[160,-20]],[7,6,5,4,180,5,0]],"c":[[1,0,2,10,-2.51]],"p":[[[2,3,4,5,6,8,9,7],0.02]],"r":{"chi":[[0,1,2,3],[1,2,3,4]],"list":[["m-80",0.4798,[-66.8,-80.6]],["t80",0.3457,[-178.3,75.8]],["p90",0.1155,[63.6,-89.7]],["m-10",0.0556,[-68.1,-14.7]]]}},"VAL":{"g":"L-peptide","a":["N","CA","CB","CG1","CG2","C","O"],"e":["N","C","C","C","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.54,0.027],[2,3,1.521,0.033],[2,4,1.521,0.033],[1,5,1.525,0.021],[5,6,1.231,0.02]],"n":[[2,1,5,111.4,1.9],[0,1,2,111.5,1.7],[3,2,4,110.8,2.2],[1,2,3,110.4,1.7],[1,2,4,110.4,1.7],[0,1,5,111,2.8],[1,5,6,120.8,1.7]],"t":[[0,1,2,3,180,15,3]],"c":[[1,0,2,5,-2.441],[2,1,3,4,-2.629]],"p":[],"r":{"chi":[[0,1,2,3]],"list":[["t",0.756,[175.7]],["m",0.1791,[-61.9]],["p",0.0619,[64.9]]]}},"MSE":{"g":"L-peptide","a":["N","CA","CB","CG","SE","CE","C","O"],"e":["N","C","C","C","SE","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.52,0.03],[3,4,1.95,0.03],[4,5,1.95,0.03],[1,6,1.525,0.021],[6,7,1.231,0.02]],"n":[[2,1,6,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,114.1,2],[2,3,4,112.7,3],[3,4,5,98.92,2.2],[0,1,6,111.2,2.8],[1,6,7,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,180,15,3],[2,3,4,5,180,15,3]],"c":[[1,0,2,6,-2.503]],"p":[]},"DA":{"g":"DNA","a":["OP3","P","OP1","OP2","O5'","C5'","C4'","O4'","C3'","O3'","C2'","C1'","N9","C8","N7","C5","C6","N6","N1","C2","N3","C4"],"e":["O","P","O","O","O","C","C","O","C","O","C","C","N","C","N","C","C","N","N","C","N","C"],"b":[[0,1,1.524,0.02],[1,2,1.524,0.02],[1,3,1.527,0.02],[1,4,1.721,0.02],[4,5,1.388,0.02],[5,6,1.517,0.02],[6,7,1.428,0.02],[6,8,1.53,0.02],[7,11,1.402,0.02],[8,9,1.414,0.02],[8,10,1.521,0.02],[10,11,1.523,0.02],[11,12,1.446,0.02],[12,13,1.372,0.02],[12,21,1.366,0.02],[13,14,1.302,0.02],[14,15,1.371,0.02],[15,16,1.406,0.02],[15,21,1.386,0.02],[16,17,1.337,0.02],[16,18,1.338,0.02],[18,19,1.33,0.02],[19,20,1.321,0.02],[20,21,1.332,0.02]],"n":[[4,1,3,99.48,3],[4,1,2,104.84,3],[3,1,2,115.26,3],[4,1,0,105.09,3],[3,1,0,115.34,3],[2,1,0,114.38,3],[5,4,1,119.85,3],[6,5,4,110.72,3],[8,6,7,105.51,3],[8,6,5,114.65,3],[7,6,5,110.91,3],[11,7,6,111.19,3],[10,8,9,111.95,3],[10,8,6,102.34,3],[9,8,6,107.52,3],[11,10,8,102.01,3],[12,11,10,114.12,3],[12,11,7,110.32,3],[10,11,7,106.8,3],[21,12,13,106.23,3],[21,12,11,125.2,3],[13,12,11,128.56,3],[14,13,12,113.1,3],[15,14,13,104.66,3],[21,15,16,116.33,3],[21,15,14,110.66,3],[16,15,14,133.01,3],[18,16,17,119.15,3],[18,16,15,118.03,3],[17,16,15,122.81,3],[19,18,16,119.06,3],[20,19,18,128.44,3],[21,20,19,111.81,3],[20,21,15,126.33,3],[20,21,12,128.31,3],[15,21,12,105.35,3]],"t":[[10,11,7,6,-11,30,1],[12,11,7,6,-135.5,30,1],[11,10,8,6,-34.1,30,1],[10,8,6,7,28.8,30,1],[8,10,11,7,28.6,30,1],[13,12,11,7,68.2,30,2],[21,12,11,7,-110.3,30,2],[11,7,6,8,-11.4,30,1],[12,11,10,8,150.8,30,1],[13,12,11,10,-52,30,2],[21,12,11,10,129.5,30,2],[11,7,6,5,113.3,30,1],[10,8,6,5,-93.6,30,1],[9,8,6,7,-89.3,30,1],[11,10,8,9,80.8,30,1],[7,6,5,4,-64.4,30,3],[8,6,5,4,54.9,30,3],[9,8,6,5,148.4,30,1],[6,5,4,1,155.7,30,3],[5,4,1,0,-50.5,30,3],[5,4,1,2,70.4,30,3],[5,4,1,3,-170.2,30,3]],"c":[[6,5,7,8,-2.453],[8,9,6,10,2.705],[11,7,12,10,-2.283]],"p":[[[11,12,13,14,15,16,17,18,19,20,21],0.02]]},"DC":{"g":"DNA","a":["OP3","P","OP1","OP2","O5'","C5'","C4'","O4'","C3'","O3'","C2'","C1'","N1","C2","O2","N3","C4","N4","C5","C6"],"e":["O","P","O","O","O","C","C","O","C","O","C","C","N","C","O","N","C","N","C","C"],"b":[[0,1,1.525,0.02],[1,2,1.525,0.02],[1,3,1.523,0.02],[1,4,1.731,0.02],[4,5,1.39,0.02],[5,6,1.517,0.02],[6,7,1.419,0.02],[6,8,1.537,0.02],[7,11,1.396,0.02],[8,9,1.41,0.02],[8,10,1.534,0.02],[10,11,1.533,0.02],[11,12,1.465,0.02],[12,13,1.402,0.02],[12,19,1.354,0.02],[13,14,1.225,0.02],[13,15,1.35,0.02],[15,16,1.319,0.02],[16,17,1.334,0.02],[16,18,1.427,0.02],[18,19,1.348,0.02]],"n":[[4,1,3,100.04,3],[4,1,2,104.24,3],[3,1,2,115.55,3],[4,1,0,104.51,3],[3,1,0,115.43,3],[2,1,0,114.46,3],[5,4,1,118.53,3],[6,5,4,110.52,3],[8,6,7,107.62,3],[8,6,5,114.12,3],[7,6,5,109.68,3],[11,7,6,113.03,3],[10,8,9,114.41,3],[10,8,6,104.74,3],[9,8,6,108.24,3],[11,10,8,106.02,3],[12,11,10,113.35,3],[12,11,7,108.17,3],[10,11,7,107.62,3],[19,12,13,120.87,3],[19,12,11,119.2,3],[13,12,11,119.9,3],[15,13,14,122.47,3],[15,13,12,118,3],[14,13,12,119.53,3],[16,15,13,121.03,3],[18,16,17,119.66,3],[18,16,15,122.18,3],[17,16,15,118.16,3],[19,18,16,116.45,3],[18,19,12,121.33,3]],"t":[[10,11,7,6,-9.9,30,1],[12,11,7,6,-132.7,30,1],[11,10,8,6,0.5,30,1],[10,8,6,7,-6.1,30,1],[8,10,11,7,5.4,30,1],[13,12,11,7,-136.6,30,3],[19,12,11,7,45.3,30,3],[11,7,6,8,10.2,30,1],[12,11,10,8,124.9,30,1],[13,12,11,10,104.1,30,3],[19,12,11,10,-73.9,30,3],[11,7,6,5,134.9,30,1],[10,8,6,5,-128.1,30,1],[9,8,6,7,-128.6,30,1],[11,10,8,9,118.9,30,1],[7,6,5,4,-65.2,30,3],[8,6,5,4,55.6,30,3],[9,8,6,5,109.5,30,1],[6,5,4,1,162.4,30,3],[5,4,1,0,-60.5,30,3],[5,4,1,2,59.9,30,3],[5,4,1,3,179.7,30,3]],"c":[[6,5,7,8,-2.442],[8,9,6,10,2.577],[11,7,12,10,-2.386]],"p":[[[11,12,13,14,15,16,17,18,19],0.02]]},"DG":{"g":"DNA","a":["OP3","P","OP1","OP2","O5'","C5'","C4'","O4'","C3'","O3'","C2'","C1'","N9","C8","N7","C5","C6","O6","N1","C2","N2","N3","C4"],"e":["O","P","O","O","O","C","C","O","C","O","C","C","N","C","N","C","C","O","N","C","N","N","C"],"b":[[0,1,1.525,0.02],[1,2,1.525,0.02],[1,3,1.523,0.02],[1,4,1.685,0.02],[4,5,1.409,0.02],[5,6,1.516,0.02],[6,7,1.446,0.02],[6,8,1.528,0.02],[7,11,1.424,0.02],[8,9,1.433,0.02],[8,10,1.525,0.02],[10,11,1.528,0.02],[11,12,1.452,0.02],[12,13,1.385,0.02],[12,22,1.373,0.02],[13,14,1.308,0.02],[14,15,1.386,0.02],[15,16,1.424,0.02],[15,22,1.391,0.02],[16,17,1.231,0.02],[16,18,1.41,0.02],[18,19,1.37,0.02],[19,20,1.351,0.02],[19,21,1.317,0.02],[21,22,1.347,0.02]],"n":[[4,1,3,100.83,3],[4,1,2,105.45,3],[3,1,2,114.98,3],[4,1,0,105.71,3],[3,1,0,114.45,3],[2,1,0,113.62,3],[5,4,1,119.25,3],[6,5,4,110.29,3],[8,6,7,105.53,3],[8,6,5,114.52,3],[7,6,5,110.81,3],[11,7,6,110.98,3],[10,8,9,112.04,3],[10,8,6,103.07,3],[9,8,6,107.5,3],[11,10,8,103.01,3],[12,11,10,114.33,3],[12,11,7,109.62,3],[10,11,7,106.61,3],[22,12,13,106.47,3],[22,12,11,125.48,3],[13,12,11,127.89,3],[14,13,12,112.55,3],[15,14,13,105.1,3],[22,15,16,118.8,3],[22,15,14,110.3,3],[16,15,14,130.9,3],[18,16,17,119.78,3],[18,16,15,110.88,3],[17,16,15,129.33,3],[19,18,16,126.01,3],[21,19,20,119.96,3],[21,19,18,122.75,3],[20,19,18,117.26,3],[22,21,19,113.56,3],[21,22,15,128,3],[21,22,12,126.43,3],[15,22,12,105.57,3]],"t":[[10,11,7,6,-8.4,30,1],[12,11,7,6,-132.6,30,1],[11,10,8,6,-32.4,30,1],[10,8,6,7,28.2,30,1],[8,10,11,7,25.8,30,1],[13,12,11,7,70.3,30,2],[22,12,11,7,-104.6,30,2],[11,7,6,8,-12.6,30,1],[12,11,10,8,147.1,30,1],[13,12,11,10,-49.3,30,2],[22,12,11,10,135.8,30,2],[11,7,6,5,111.9,30,1],[10,8,6,5,-93.9,30,1],[9,8,6,7,-90.3,30,1],[11,10,8,9,82.9,30,1],[7,6,5,4,-70.6,30,3],[8,6,5,4,48.6,30,3],[9,8,6,5,147.6,30,1],[6,5,4,1,162.6,30,3],[5,4,1,0,-63.9,30,3],[5,4,1,2,56.7,30,3],[5,4,1,3,176.6,30,3]],"c":[[6,5,7,8,-2.486],[8,9,6,10,2.726],[11,7,12,10,-2.357]],"p":[[[11,12,13,14,15,16,17,18,19,20,21,22],0.02]]},"DT":{"g":"DNA","a":["OP3","P","OP1","OP2","O5'","C5'","C4'","O4'","C3'","O3'","C2'","C1'","N1","C2","O2","N3","C4","O4","C5","C7","C6"],"e":["O","P","O","O","O","C","C","O","C","O","C","C","N","C","O","N","C","O","C","C","C"],"b":[[0,1,1.525,0.02],[1,2,1.523,0.02],[1,3,1.526,0.02],[1,4,1.725,0.02],[4,5,1.39,0.02],[5,6,1.516,0.02],[6,7,1.43,0.02],[6,8,1.54,0.02],[7,11,1.403,0.02],[8,9,1.41,0.02],[8,10,1.525,0.02],[10,11,1.524,0.02],[11,12,1.458,0.02],[12,13,1.376,0.02],[12,20,1.373,0.02],[13,14,1.215,0.02],[13,15,1.371,0.02],[15,16,1.384,0.02],[16,17,1.217,0.02],[16,18,1.449,0.02],[18,19,1.494,0.02],[18,20,1.345,0.02]],"n":[[4,1,3,99.92,3],[4,1,2,104.58,3],[3,1,2,115.34,3],[4,1,0,104.39,3],[3,1,0,115.36,3],[2,1,0,114.65,3],[5,4,1,118.72,3],[6,5,4,110.66,3],[8,6,7,106.2,3],[8,6,5,114.33,3],[7,6,5,110.78,3],[11,7,6,111.41,3],[10,8,9,113.8,3],[10,8,6,102.45,3],[9,8,6,113.3,3],[11,10,8,102.75,3],[12,11,10,114.56,3],[12,11,7,109.04,3],[10,11,7,106.46,3],[20,12,13,121.29,3],[20,12,11,119.3,3],[13,12,11,119.34,3],[15,13,14,121.69,3],[15,13,12,114.22,3],[14,13,12,124.09,3],[16,15,13,128.2,3],[18,16,17,125.35,3],[18,16,15,114.32,3],[17,16,15,120.33,3],[20,18,19,122.92,3],[20,18,16,118.05,3],[19,18,16,119.02,3],[18,20,12,123.9,3]],"t":[[10,11,7,6,-15.5,30,1],[12,11,7,6,-139.6,30,1],[11,10,8,6,-31.7,30,1],[10,8,6,7,23.6,30,1],[8,10,11,7,29.8,30,1],[13,12,11,7,-119.6,30,3],[20,12,11,7,57.6,30,3],[11,7,6,8,-5.4,30,1],[12,11,10,8,150.4,30,1],[13,12,11,10,121.2,30,3],[20,12,11,10,-61.5,30,3],[11,7,6,5,119.3,30,1],[10,8,6,5,-98.8,30,1],[9,8,6,7,-99.4,30,1],[11,10,8,9,91,30,1],[19,18,20,12,-179.6,30,1],[19,18,16,15,179.7,30,1],[7,6,5,4,-68.1,30,3],[8,6,5,4,51.8,30,3],[9,8,6,5,138.1,30,1],[19,18,16,17,-0.1,30,1],[6,5,4,1,156.5,30,3],[5,4,1,0,-55.5,30,3],[5,4,1,2,65.3,30,3],[5,4,1,3,-175,30,3]],"c":[[6,5,7,8,-2.465],[8,9,6,10,2.49],[11,7,12,10,-2.341]],"p":[[[11,12,13,14,15,16,17,18,20],0.02]]},"A":{"g":"RNA","a":["P","OP1","OP2","O5'","C5'","C4'","O4'","C1'","N9","C8","N7","C5","C4","N3","C2","N1","C6","N6","C2'","O2'","C3'","O3'"],"e":["P","O","O","O","C","C","O","C","N","C","N","C","C","N","C","N","C","N","C","O","C","O"],"b":[[0,3,1.593,0.01],[0,1,1.485,0.02],[0,2,1.485,0.02],[7,18,1.529,0.011],[18,20,1.523,0.011],[20,5,1.521,0.01],[20,21,1.417,0.014],[5,4,1.508,0.007],[5,6,1.451,0.013],[6,7,1.412,0.013],[4,3,1.424,0.016],[18,19,1.42,0.01],[15,14,1.339,0.009],[14,13,1.331,0.009],[13,12,1.344,0.006],[12,11,1.383,0.007],[11,16,1.406,0.009],[16,15,1.351,0.007],[11,10,1.388,0.006],[10,9,1.311,0.007],[9,8,1.373,0.008],[8,12,1.374,0.006],[16,17,1.335,0.008],[8,7,1.483,0.015]],"n":[[16,15,14,118.6,0.6],[15,14,13,129.3,0.5],[14,13,12,110.6,0.5],[13,12,11,126.8,0.7],[12,11,16,117,0.5],[11,16,15,117.7,0.5],[12,11,10,110.7,0.5],[11,10,9,103.9,0.5],[10,9,8,113.8,0.5],[9,8,12,105.8,0.4],[7,8,12,126.3,1.8],[7,8,9,127.7,1.8],[8,12,11,105.8,0.4],[13,12,8,127.4,0.8],[16,11,10,132.3,0.7],[15,16,17,118.6,0.6],[11,16,17,123.7,0.8],[8,7,6,108.5,0.7],[8,7,18,112,1.1],[6,7,18,107.6,0.9],[7,18,20,101.3,0.7],[18,20,5,102.6,1],[18,20,21,113.7,1.6],[21,20,5,113,2],[20,5,4,116,1.6],[20,5,6,104,1],[6,5,4,109.8,0.9],[5,6,7,109.9,0.8],[5,4,3,109.4,0.8],[4,3,0,120.9,1.6],[3,0,1,110.7,3],[1,0,2,119.6,3],[3,0,2,110.7,3],[7,18,19,110.6,3],[19,18,20,113.3,2.9]],"t":[[0,3,4,5,175,13,3],[3,4,5,20,180,6.4,3],[4,5,20,21,81.8,5.2,3],[5,6,7,18,3.9,5,3],[6,7,18,20,-25.6,3.8,3],[7,18,20,5,36.3,3.1,1],[18,20,5,6,-35.1,4,1],[20,5,6,7,19.8,5.2,3],[6,7,8,12,-123,24.3,2]],"c":[[20,18,21,5,2.477],[5,20,6,4,2.497],[7,8,6,18,2.471],[18,7,19,20,2.618]],"p":[[[15,14,13,12,11,16,17,10,9,8,7],0.02]]},"C":{"g":"RNA","a":["P","OP1","OP2","O5'","C5'","C4'","O4'","C1'","N1","C2","O2","N3","C4","N4","C5","C6","C2'","O2'","C3'","O3'"],"e":["P","O","O","O","C","C","O","C","N","C","O","N","C","N","C","C","C","O","C","O"],"b":[[0,3,1.593,0.01],[0,1,1.485,0.02],[0,2,1.485,0.02],[7,16,1.529,0.011],[16,18,1.523,0.011],[18,5,1.521,0.01],[18,19,1.417,0.014],[5,4,1.508,0.007],[5,6,1.451,0.013],[6,7,1.412,0.013],[4,3,1.424,0.016],[16,17,1.42,0.01],[8,9,1.397,0.01],[9,11,1.353,0.008],[11,12,1.335,0.007],[12,14,1.425,0.008],[14,15,1.339,0.008],[15,8,1.367,0.006],[9,10,1.24,0.009],[12,13,1.335,0.009],[8,7,1.483,0.015]],"n":[[15,8,9,120.3,0.4],[7,8,9,118.8,1.1],[7,8,15,120.8,1.2],[8,9,11,119.2,0.7],[9,11,12,119.9,0.5],[11,12,14,121.9,0.4],[12,14,15,117.4,0.5],[14,15,8,121,0.5],[8,9,10,118.9,0.6],[11,9,10,121.9,0.7],[11,12,13,118,0.7],[14,12,13,120.2,0.7],[8,7,6,108.5,0.7],[8,7,16,112,1.1],[6,7,16,107.6,0.9],[7,16,18,101.3,0.7],[16,18,5,102.6,1],[16,18,19,113.7,1.6],[19,18,5,113,2],[18,5,4,116,1.6],[18,5,6,104,1],[6,5,4,109.8,0.9],[5,6,7,109.9,0.8],[5,4,3,109.4,0.8],[4,3,0,120.9,1.6],[3,0,1,110.7,3],[1,0,2,119.6,3],[3,0,2,110.7,3],[7,16,17,110.6,3],[17,16,18,113.3,2.9]],"t":[[0,3,4,5,175,13,3],[3,4,5,18,180,6.4,3],[4,5,18,19,81.8,5.2,3],[5,6,7,16,3.9,5,3],[6,7,16,18,-25.6,3.8,3],[7,16,18,5,36.3,3.1,1],[16,18,5,6,-35.1,4,1],[18,5,6,7,19.8,5.2,3],[6,7,8,9,-123,24.3,2],[14,15,8,7,-106.5,30,2],[14,15,8,9,-0.4,30,2],[4,3,0,1,-107.5,30,3],[4,3,0,2,27.7,30,3]],"c":[[18,16,19,5,2.477],[5,18,6,4,2.497],[7,8,6,16,2.471],[16,7,17,18,2.618]],"p":[[[8,9,10,11,12,13,14,15,7],0.02]]},"G":{"g":"RNA","a":["P","OP1","OP2","O5'","C5'","C4'","O4'","C1'","N9","C8","N7","C5","C4","N3","C2","N2","N1","C6","O6","C2'","O2'","C3'","O3'"],"e":["P","O","O","O","C","C","O","C","N","C","N","C","C","N","C","N","N","C","O","C","O","C","O"],"b":[[0,3,1.593,0.01],[0,1,1.485,0.02],[0,2,1.485,0.02],[7,19,1.529,0.011],[19,21,1.523,0.011],[21,5,1.521,0.01],[21,22,1.417,0.014],[5,4,1.508,0.007],[5,6,1.451,0.013],[6,7,1.412,0.013],[4,3,1.424,0.016],[19,20,1.42,0.01],[16,14,1.373,0.008],[14,13,1.323,0.008],[13,12,1.35,0.007],[12,11,1.379,0.007],[11,17,1.419,0.01],[17,16,1.391,0.007],[11,10,1.388,0.006],[10,9,1.305,0.006],[9,8,1.374,0.007],[8,12,1.375,0.008],[14,15,1.341,0.01],[17,18,1.237,0.009],[8,7,1.483,0.015]],"n":[[17,16,14,125.1,0.6],[16,14,13,123.9,0.6],[14,13,12,111.9,0.5],[13,12,11,128.6,0.5],[12,11,17,118.8,0.6],[11,17,16,111.5,0.5],[12,11,10,110.8,0.4],[11,10,9,104.3,0.5],[10,9,8,113.1,0.5],[9,8,12,106.4,0.4],[7,8,12,126.5,1.3],[7,8,9,127,1.3],[8,12,11,105.4,0.4],[13,12,8,126,0.6],[17,11,10,130.4,0.6],[16,14,15,116.2,0.9],[13,14,15,119.9,0.7],[16,17,18,119.9,0.6],[11,17,18,128.6,0.6],[8,7,6,108.5,0.7],[8,7,19,112,1.1],[6,7,19,107.6,0.9],[7,19,21,101.3,0.7],[19,21,5,102.6,1],[19,21,22,113.7,1.6],[22,21,5,113,2],[21,5,4,116,1.6],[21,5,6,104,1],[6,5,4,109.8,0.9],[5,6,7,109.9,0.8],[5,4,3,109.4,0.8],[4,3,0,120.9,1.6],[3,0,1,110.7,3],[1,0,2,119.6,3],[3,0,2,110.7,3],[7,19,20,110.6,3],[20,19,21,113.3,2.9]],"t":[[0,3,4,5,175,13,3],[3,4,5,21,180,6.4,3],[4,5,21,22,81.8,5.2,3],[5,6,7,19,3.9,5,3],[6,7,19,21,-25.6,3.8,3],[7,19,21,5,36.3,3.1,1],[19,21,5,6,-35.1,4,1],[21,5,6,7,19.8,5.2,3],[6,7,8,12,-123,24.3,2],[16,17,11,10,179.5,30,2],[16,17,11,12,-1.6,30,2],[18,17,11,10,-63,30,2],[18,17,11,12,115.9,30,2],[4,3,0,1,-3.5,30,3],[4,3,0,2,130.7,30,3]],"c":[[21,19,22,5,2.477],[5,21,6,4,2.497],[7,8,6,19,2.471],[19,7,20,21,2.618]],"p":[[[16,14,15,13,12,11,17,18,10,9,8,7],0.02]]},"U":{"g":"RNA","a":["P","OP1","OP2","O5'","C5'","C4'","O4'","C1'","N1","C2","O2","N3","C4","O4","C5","C6","C2'","O2'","C3'","O3'"],"e":["P","O","O","O","C","C","O","C","N","C","O","N","C","O","C","C","C","O","C","O"],"b":[[0,3,1.593,0.01],[0,1,1.485,0.02],[0,2,1.485,0.02],[7,16,1.529,0.011],[16,18,1.523,0.011],[18,5,1.521,0.01],[18,19,1.417,0.014],[5,4,1.508,0.007],[5,6,1.451,0.013],[6,7,1.412,0.013],[4,3,1.424,0.016],[16,17,1.42,0.01],[8,9,1.381,0.009],[9,11,1.373,0.007],[11,12,1.38,0.009],[12,14,1.431,0.009],[14,15,1.337,0.009],[15,8,1.375,0.009],[9,10,1.219,0.009],[12,13,1.232,0.008],[8,7,1.483,0.015]],"n":[[15,8,9,121,0.6],[7,8,9,117.7,1.2],[7,8,15,121.2,1.4],[8,9,11,114.9,0.6],[9,11,12,127,0.6],[11,12,14,114.6,0.6],[12,14,15,119.7,0.6],[14,15,8,122.7,0.5],[8,9,10,122.8,0.7],[11,9,10,122.2,0.7],[11,12,13,119.4,0.7],[14,12,13,125.9,0.6],[8,7,6,108.5,0.7],[8,7,16,112,1.1],[6,7,16,107.6,0.9],[7,16,18,101.3,0.7],[16,18,5,102.6,1],[16,18,19,113.7,1.6],[19,18,5,113,2],[18,5,4,116,1.6],[18,5,6,104,1],[6,5,4,109.8,0.9],[5,6,7,109.9,0.8],[5,4,3,109.4,0.8],[4,3,0,120.9,1.6],[3,0,1,110.7,3],[1,0,2,119.6,3],[3,0,2,110.7,3],[7,16,17,110.6,3],[17,16,18,113.3,2.9]],"t":[[14,15,8,7,-57.9,30,2],[14,15,8,9,0.1,30,2],[4,3,0,1,-103,30,3],[4,3,0,2,32.2,30,3],[0,3,4,5,175,13,3],[6,7,8,9,-123,24.3,2],[4,5,18,19,81.8,5.2,3],[3,4,5,18,180,6.4,3],[5,6,7,16,3.9,5,3],[6,7,16,18,-25.6,3.8,3],[7,16,18,5,36.3,3.1,1],[16,18,5,6,-35.1,4,1],[18,5,6,7,19.8,5.2,3]],"c":[[18,16,19,5,2.477],[5,18,6,4,2.497],[7,8,6,16,2.471],[16,7,17,18,2.618]],"p":[[[8,9,10,11,12,13,14,15,7],0.02]]},"HOH":{"g":"ligand","a":["O"],"e":["O"],"b":[],"n":[],"t":[],"c":[],"p":[]},"SO4":{"g":"ligand","a":["S","O1","O2","O3","O4"],"e":["S","O","O","O","O"],"b":[[0,1,1.498,0.02],[0,2,1.498,0.02],[0,3,1.499,0.02],[0,4,1.499,0.02]],"n":[[4,0,3,109.51,3],[4,0,2,109.5,3],[3,0,2,109.51,3],[4,0,1,109.48,3],[3,0,1,109.33,3],[2,0,1,109.49,3]],"t":[],"c":[],"p":[]},"PO4":{"g":"ligand","a":["P","O1","O2","O3","O4"],"e":["P","O","O","O","O"],"b":[[0,1,1.565,0.02],[0,2,1.567,0.02],[0,3,1.569,0.02],[0,4,1.568,0.02]],"n":[[4,0,3,109.43,3],[4,0,2,109.35,3],[3,0,2,109.83,3],[4,0,1,109.77,3],[3,0,1,109.24,3],[2,0,1,109.21,3]],"t":[],"c":[],"p":[]},"GOL":{"g":"ligand","a":["C1","O1","C2","O2","C3","O3"],"e":["C","O","C","O","C","O"],"b":[[0,1,1.408,0.02],[0,2,1.514,0.02],[2,3,1.41,0.02],[2,4,1.52,0.02],[4,5,1.411,0.02]],"n":[[2,0,1,109.28,3],[4,2,3,111.25,3],[4,2,0,110.15,3],[3,2,0,108.63,3],[5,4,2,107.75,3]],"t":[[5,4,2,0,-180,30,3],[3,2,0,1,64.4,30,3]],"c":[],"p":[]},"EDO":{"g":"ligand","a":["C1","O1","C2","O2"],"e":["C","O","C","O"],"b":[[0,1,1.41,0.02],[0,2,1.508,0.02],[2,3,1.41,0.02]],"n":[[2,0,1,109.84,3],[3,2,0,109.8,3]],"t":[[3,2,0,1,66.7,30,3]],"c":[],"p":[]},"ACT":{"g":"ligand","a":["C","O","OXT","CH3"],"e":["C","O","O","C"],"b":[[0,1,1.249,0.02],[0,2,1.247,0.02],[0,3,1.54,0.02]],"n":[[3,0,2,117.43,3],[3,0,1,115.93,3],[2,0,1,126.64,3]],"t":[],"c":[],"p":[[[0,1,2,3],0.02]]},"ACY":{"g":"ligand","a":["C","O","OXT","CH3"],"e":["C","O","O","C"],"b":[[0,1,1.248,0.02],[0,2,1.248,0.02],[0,3,1.54,0.02]],"n":[[3,0,2,116.46,3],[3,0,1,116.83,3],[2,0,1,126.68,3]],"t":[],"c":[],"p":[[[0,1,2,3],0.02]]},"FMT":{"g":"ligand","a":["C","O1","O2"],"e":["C","O","O"],"b":[[0,1,1.243,0.02],[0,2,1.244,0.02]],"n":[[2,0,1,128.77,3]],"t":[],"c":[],"p":[]},"DMS":{"g":"ligand","a":["S","O","C1","C2"],"e":["S","O","C","C"],"b":[[0,1,1.51,0.02],[0,2,1.805,0.02],[0,3,1.805,0.02]],"n":[[3,0,2,97.15,3],[3,0,1,106.74,3],[2,0,1,106.61,3]],"t":[],"c":[],"p":[]},"PEG":{"g":"ligand","a":["C1","O1","C2","O2","C3","C4","O4"],"e":["C","O","C","O","C","C","O"],"b":[[0,1,1.41,0.02],[0,2,1.507,0.02],[2,3,1.405,0.02],[3,4,1.405,0.02],[4,5,1.507,0.02],[5,6,1.409,0.02]],"n":[[2,0,1,109.63,3],[3,2,0,110.21,3],[4,3,2,112.42,3],[5,4,3,110.23,3],[6,5,4,109.58,3]],"t":[[3,2,0,1,65.1,30,3],[5,4,3,2,-179.9,30,3],[6,5,4,3,65.5,30,3],[4,3,2,0,-179.8,30,3]],"c":[],"p":[]},"PGE":{"g":"ligand","a":["C1","O1","C2","O2","C3","C4","O4","C6","C5","O3"],"e":["C","O","C","O","C","C","O","C","C","O"],"b":[[0,1,1.41,0.02],[0,2,1.508,0.02],[2,3,1.409,0.02],[3,4,1.406,0.02],[4,5,1.513,0.02],[5,9,1.405,0.02],[6,7,1.409,0.02],[7,8,1.516,0.02],[8,9,1.404,0.02]],"n":[[2,0,1,109.53,3],[3,2,0,109.43,3],[4,3,2,115.71,3],[5,4,3,114.26,3],[9,5,4,110.53,3],[8,7,6,107.55,3],[9,8,7,108.03,3],[8,9,5,113.21,3]],"t":[[3,2,0,1,-67.2,30,3],[5,4,3,2,-91.1,30,3],[9,5,4,3,70.1,30,3],[7,8,9,5,177.6,30,1],[9,8,7,6,178,30,3],[4,3,2,0,-168.7,30,3],[8,9,5,4,-178.5,30,3]],"c":[],"p":[]},"PG4":{"g":"ligand","a":["O1","C1","C2","O2","C3","C4","O3","C5","C6","O4","C7","C8","O5"],"e":["O","C","C","O","C","C","O","C","C","O","C","C","O"],"b":[[0,1,1.409,0.02],[1,2,1.507,0.02],[2,3,1.405,0.02],[3,4,1.404,0.02],[4,5,1.507,0.02],[5,6,1.405,0.02],[6,7,1.405,0.02],[7,8,1.507,0.02],[8,9,1.404,0.02],[9,10,1.405,0.02],[10,11,1.507,0.02],[11,12,1.409,0.02]],"n":[[2,1,0,109.64,3],[3,2,1,110.07,3],[4,3,2,112.68,3],[5,4,3,109.71,3],[6,5,4,109.56,3],[7,6,5,113.09,3],[8,7,6,109.53,3],[9,8,7,109.63,3],[10,9,8,112.72,3],[11,10,9,110.06,3],[12,11,10,109.65,3]],"t":[[3,2,1,0,65.4,30,3],[5,4,3,2,-179.2,30,3],[6,5,4,3,65.8,30,3],[8,7,6,5,-179.6,30,3],[9,8,7,6,65.6,30,3],[11,10,9,8,178.7,30,3],[12,11,10,9,65.2,30,3],[4,3,2,1,179.3,30,3],[7,6,5,4,-179.4,30,3],[10,9,8,7,-179.1,30,3]],"c":[],"p":[]},"P6G":{"g":"ligand","a":["O1","C2","C3","O4","C5","C6","O7","C8","C9","O10","C11","C12","O13","C14","C15","O16","C17","C18","O19"],"e":["O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O"],"b":[[0,1,1.409,0.02],[1,2,1.507,0.02],[2,3,1.405,0.02],[3,4,1.404,0.02],[4,5,1.507,0.02],[5,6,1.405,0.02],[6,7,1.404,0.02],[7,8,1.507,0.02],[8,9,1.405,0.02],[9,10,1.405,0.02],[10,11,1.507,0.02],[11,12,1.404,0.02],[12,13,1.405,0.02],[13,14,1.507,0.02],[14,15,1.404,0.02],[15,16,1.405,0.02],[16,17,1.507,0.02],[17,18,1.409,0.02]],"n":[[2,1,0,109.68,3],[3,2,1,110,3],[4,3,2,112.64,3],[5,4,3,109.92,3],[6,5,4,109.88,3],[7,6,5,112.61,3],[8,7,6,109.93,3],[9,8,7,110.03,3],[10,9,8,112.46,3],[11,10,9,110.02,3],[12,11,10,109.94,3],[13,12,11,112.59,3],[14,13,12,109.9,3],[15,14,13,109.91,3],[16,15,14,112.64,3],[17,16,15,109.99,3],[18,17,16,109.62,3]],"t":[[3,2,1,0,64.9,30,3],[5,4,3,2,178.3,30,3],[6,5,4,3,63.8,30,3],[8,7,6,5,176.6,30,3],[9,8,7,6,63.9,30,3],[11,10,9,8,177.3,30,3],[12,11,10,9,63.7,30,3],[14,13,12,11,177.2,30,3],[15,14,13,12,64,30,3],[17,16,15,14,177,30,3],[18,17,16,15,65.4,30,3],[4,3,2,1,176.5,30,3],[7,6,5,4,176.7,30,3],[10,9,8,7,177.3,30,3],[13,12,11,10,176.9,30,3],[16,15,14,13,178,30,3]],"c":[],"p":[]},"MPD":{"g":"ligand","a":["C1","C2","O2","CM","C3","C4","O4","C5"],"e":["C","C","O","C","C","C","O","C"],"b":[[0,1,1.525,0.02],[1,2,1.421,0.02],[1,3,1.53,0.02],[1,4,1.539,0.02],[4,5,1.523,0.02],[5,6,1.425,0.02],[5,7,1.521,0.02]],"n":[[4,1,3,111.41,3],[4,1,2,110.69,3],[3,1,2,110.04,3],[4,1,0,108.71,3],[3,1,0,109.39,3],[2,1,0,106.47,3],[5,4,1,116.38,3],[7,5,6,110.96,3],[7,5,4,111.45,3],[6,5,4,108.01,3]],"t":[[5,4,1,0,175.2,30,3],[6,5,4,1,55.5,30,3],[7,5,4,1,177.6,30,3]],"c":[[5,4,6,7,-2.474]],"p":[]},"TRS":{"g":"ligand","a":["C","C1","C2","C3","N","O1","O2","O3"],"e":["C","C","C","C","N","O","O","O"],"b":[[0,1,1.533,0.02],[0,2,1.525,0.02],[0,3,1.525,0.02],[0,4,1.501,0.02],[1,5,1.4,0.02],[2,6,1.403,0.02],[3,7,1.404,0.02]],"n":[[4,0,3,107.67,3],[4,0,2,107.6,3],[3,0,2,109.47,3],[4,0,1,106.35,3],[3,0,1,112.58,3],[2,0,1,112.87,3],[5,1,0,107.42,3],[6,2,0,108.54,3],[7,3,0,108.5,3]],"t":[[6,2,0,1,56.7,30,3],[7,3,0,1,-58.5,30,3],[5,1,0,2,61.2,30,3]],"c":[],"p":[]},"EPE":{"g":"ligand","a":["N1","C2","C3","N4","C5","C6","C7","C8","O8","C9","C10","S","O1S","O2S","O3S"],"e":["N","C","C","N","C","C","C","C","O","C","C","S","O","O","O"],"b":[[0,1,1.449,0.02],[0,5,1.449,0.02],[0,9,1.45,0.02],[1,2,1.518,0.02],[2,3,1.451,0.02],[3,4,1.451,0.02],[3,6,1.451,0.02],[4,5,1.516,0.02],[6,7,1.515,0.02],[7,8,1.409,0.02],[9,10,1.522,0.02],[10,11,1.804,0.02],[11,12,1.476,0.02],[11,13,1.477,0.02],[11,14,1.477,0.02]],"n":[[9,0,5,111.79,3],[9,0,1,113.24,3],[5,0,1,109.27,3],[2,1,0,110.72,3],[3,2,1,111.37,3],[6,3,4,110.44,3],[6,3,2,112.48,3],[4,3,2,109.92,3],[5,4,3,111.24,3],[4,5,0,110.37,3],[7,6,3,115.04,3],[8,7,6,109.64,3],[10,9,0,112.11,3],[11,10,9,112.58,3],[14,11,13,113.09,3],[14,11,12,112.95,3],[13,11,12,113.33,3],[14,11,10,105.76,3],[13,11,10,105.51,3],[12,11,10,105.27,3]],"t":[[3,2,1,0,-57.3,30,1],[3,4,5,0,58.5,30,1],[4,5,0,1,-58.8,30,1],[5,0,1,2,58.3,30,1],[5,4,3,2,-56,30,1],[10,9,0,1,70.7,30,3],[7,6,3,2,69,30,3],[11,10,9,0,165.6,30,3],[8,7,6,3,61.8,30,3],[12,11,10,9,178.9,30,3],[4,3,2,1,55.4,30,1],[6,3,2,1,178.9,30,1]],"c":[],"p":[]},"MES":{"g":"ligand","a":["O1","C2","C3","N4","C5","C6","C7","C8","S","O1S","O2S","O3S"],"e":["O","C","C","N","C","C","C","C","S","O","O","O"],"b":[[0,1,1.405,0.02],[0,5,1.405,0.02],[1,2,1.515,0.02],[2,3,1.496,0.02],[3,4,1.495,0.02],[3,6,1.496,0.02],[4,5,1.517,0.02],[6,7,1.513,0.02],[7,8,1.814,0.02],[8,9,1.474,0.02],[8,10,1.471,0.02],[8,11,1.474,0.02]],"n":[[5,0,1,110.82,3],[2,1,0,111.52,3],[3,2,1,110.31,3],[6,3,4,113.12,3],[6,3,2,110.69,3],[4,3,2,109.71,3],[5,4,3,110.28,3],[4,5,0,111.87,3],[7,6,3,112.59,3],[8,7,6,110.62,3],[11,8,10,113.78,3],[11,8,9,113.35,3],[10,8,9,114.05,3],[11,8,7,105.2,3],[10,8,7,104.39,3],[9,8,7,104.75,3]],"t":[[3,2,1,0,-57.2,30,1],[3,4,5,0,56.5,30,1],[4,5,0,1,-60.3,30,1],[8,7,6,3,-172.3,30,3],[9,8,7,6,-61.3,30,3],[4,3,2,1,52.9,30,1],[5,0,1,2,60.5,30,1],[5,4,3,2,-52.4,30,1],[6,3,2,1,178.4,30,1],[6,3,4,5,-176.6,30,1],[7,6,3,2,171.8,30,3],[7,6,3,4,-64.6,30,3]],"c":[[3,2,4,6,-2.398]],"p":[]},"BME":{"g":"ligand","a":["C1","C2","O1","S2"],"e":["C","C","O","S"],"b":[[0,1,1.511,0.02],[0,2,1.408,0.02],[1,3,1.828,0.02]],"n":[[2,0,1,108.57,3],[3,1,0,109.46,3]],"t":[[3,1,0,2,56.8,30,3]],"c":[],"p":[]},"IMD":{"g":"ligand","a":["N1","C2","N3","C4","C5"],"e":["N","C","N","C","C"],"b":[[0,1,1.321,0.02],[0,4,1.369,0.02],[1,2,1.321,0.02],[2,3,1.369,0.02],[3,4,1.355,0.02]],"n":[[4,0,1,109.85,3],[2,1,0,107.41,3],[3,2,1,109.84,3],[4,3,2,106.45,3],[3,4,0,106.44,3]],"t":[],"c":[],"p":[[[0,1,2,3,4],0.02]]},"NO3":{"g":"ligand","a":["N","O1","O2","O3"],"e":["N","O","O","O"],"b":[[0,1,1.237,0.02],[0,2,1.237,0.02],[0,3,1.237,0.02]],"n":[[3,0,2,120.03,3],[3,0,1,119.97,3],[2,0,1,119.99,3]],"t":[],"c":[],"p":[[[0,1,2,3],0.02]]},"CIT":{"g":"ligand","a":["C1","O1","O2","C2","C3","O7","C4","C5","O3","O4","C6","O5","O6"],"e":["C","O","O","C","C","O","C","C","O","O","C","O","O"],"b":[[0,1,1.252,0.02],[0,2,1.249,0.02],[0,3,1.541,0.02],[3,4,1.54,0.02],[4,5,1.411,0.02],[4,6,1.539,0.02],[4,10,1.561,0.02],[6,7,1.535,0.02],[7,8,1.242,0.02],[7,9,1.264,0.02],[10,11,1.252,0.02],[10,12,1.246,0.02]],"n":[[3,0,2,116.82,3],[3,0,1,117.59,3],[2,0,1,125.58,3],[4,3,0,114.35,3],[10,4,6,108.69,3],[10,4,5,112.1,3],[6,4,5,109.48,3],[10,4,3,107.38,3],[6,4,3,112.05,3],[5,4,3,107.16,3],[7,6,4,113.94,3],[9,7,8,125.04,3],[9,7,6,116.51,3],[8,7,6,118.42,3],[12,10,11,126,3],[12,10,4,118.28,3],[11,10,4,115.71,3]],"t":[[5,4,3,0,-44.3,30,3],[4,3,0,1,-67.9,30,3],[7,6,4,3,-176.9,30,3],[11,10,4,3,-67.9,30,3],[8,7,6,4,-146.4,30,3]],"c":[],"p":[[[0,1,2,3],0.02],[[6,7,8,9],0.02],[[4,10,11,12],0.02]]},"TLA":{"g":"ligand","a":["O1","O11","C1","C2","O2","C3","O3","C4","O4","O41"],"e":["O","O","C","C","O","C","O","C","O","O"],"b":[[0,2,1.253,0.02],[1,2,1.241,0.02],[2,3,1.543,0.02],[3,4,1.405,0.02],[3,5,1.525,0.02],[5,6,1.405,0.02],[5,7,1.543,0.02],[7,8,1.253,0.02],[7,9,1.241,0.02]],"n":[[3,2,1,117.72,3],[3,2,0,115.01,3],[1,2,0,127.27,3],[5,3,4,111.22,3],[5,3,2,110.68,3],[4,3,2,109.51,3],[7,5,6,109.5,3],[7,5,3,110.75,3],[6,5,3,111.21,3],[9,7,8,127.29,3],[9,7,5,117.72,3],[8,7,5,114.99,3]],"t":[[4,3,2,0,1.8,30,2],[5,3,2,0,-121.1,30,2],[4,3,2,1,-177.8,30,2],[5,3,2,1,59.2,30,2],[6,5,3,2,54.3,30,3],[7,5,3,2,176.3,30,3],[8,7,5,3,-121.6,30,2],[9,7,5,3,58.8,30,2],[6,5,3,4,-67.6,30,3],[7,5,3,4,54.4,30,3],[8,7,5,6,1.4,30,2],[9,7,5,6,-178.2,30,2]],"c":[[3,2,4,5,2.446],[5,6,3,7,2.444]],"p":[[[0,1,2,3],0.02],[[5,7,8,9],0.02]]},"MLI":{"g":"ligand","a":["C1","C2","C3","O6","O7","O8","O9"],"e":["C","C","C","O","O","O","O"],"b":[[0,1,1.528,0.02],[0,2,1.543,0.02],[1,3,1.251,0.02],[1,4,1.25,0.02],[2,5,1.247,0.02],[2,6,1.248,0.02]],"n":[[2,0,1,113.15,3],[4,1,3,125.73,3],[4,1,0,117.79,3],[3,1,0,116.43,3],[6,2,5,126.1,3],[6,2,0,116.23,3],[5,2,0,117.65,3]],"t":[[5,2,0,1,-22.4,30,3],[3,1,0,2,-80.3,30,3]],"c":[],"p":[[[0,1,3,4],0.02],[[0,2,5,6],0.02]]},"SIN":{"g":"ligand","a":["C1","O1","O2","C2","C3","C4","O3","O4"],"e":["C","O","O","C","C","C","O","O"],"b":[[0,1,1.261,0.02],[0,2,1.261,0.02],[0,3,1.536,0.02],[3,4,1.529,0.02],[4,5,1.542,0.02],[5,6,1.261,0.02],[5,7,1.257,0.02]],"n":[[3,0,2,116.83,3],[3,0,1,117.72,3],[2,0,1,125.43,3],[4,3,0,111.15,3],[5,4,3,116.29,3],[7,5,6,125.74,3],[7,5,4,118.6,3],[6,5,4,115.66,3]],"t":[[5,4,3,0,177.5,30,3],[4,3,0,1,101.5,30,3],[4,3,0,2,-77,30,3],[6,5,4,3,174.8,30,3],[7,5,4,3,-5.8,30,3]],"c":[],"p":[[[0,1,2,3],0.02],[[4,5,6,7],0.02]]},"BTB":{"g":"ligand","a":["C1","O1","C2","C3","O3","C4","O4","N","C5","C6","O6","C7","C8","O8"],"e":["C","O","C","C","O","C","O","N","C","C","O","C","C","O"],"b":[[0,1,1.405,0.02],[0,2,1.54,0.02],[2,3,1.546,0.02],[2,5,1.539,0.02],[2,7,1.468,0.02],[3,4,1.4,0.02],[5,6,1.413,0.02],[7,8,1.452,0.02],[7,11,1.453,0.02],[8,9,1.519,0.02],[9,10,1.419,0.02],[11,12,1.52,0.02],[12,13,1.414,0.02]],"n":[[2,0,1,110.95,3],[7,2,5,111.68,3],[7,2,3,108.76,3],[5,2,3,105.05,3],[7,2,0,113.95,3],[5,2,0,110.98,3],[3,2,0,105.83,3],[4,3,2,113.23,3],[6,5,2,112.86,3],[11,7,8,113.78,3],[11,7,2,118.06,3],[8,7,2,116.34,3],[9,8,7,114.73,3],[10,9,8,110.33,3],[12,11,7,115.52,3],[13,12,11,111.14,3]],"t":[[4,3,2,0,-177.1,30,3],[6,5,2,0,-41.2,30,3],[8,7,2,0,-56.2,30,3],[3,2,0,1,-163.2,30,3],[9,8,7,2,-120.7,30,3],[12,11,7,2,135.6,30,3],[10,9,8,7,63.9,30,3],[13,12,11,7,82.6,30,3]],"c":[],"p":[]},"NAG":{"g":"D-saccharide","a":["C1","C2","C3","C4","C5","C6","C7","C8","N2","O1","O3","O4","O5","O6","O7"],"e":["C","C","C","C","C","C","C","C","N","O","O","O","O","O","O"],"b":[[0,1,1.532,0.02],[0,9,1.376,0.02],[0,12,1.406,0.02],[1,2,1.526,0.02],[1,8,1.439,0.02],[2,3,1.524,0.02],[2,10,1.403,0.02],[3,4,1.532,0.02],[3,11,1.409,0.02],[4,5,1.513,0.02],[4,12,1.413,0.02],[5,13,1.408,0.02],[6,7,1.509,0.02],[6,8,1.346,0.02],[6,14,1.222,0.02]],"n":[[12,0,9,108.68,3],[12,0,1,110.06,3],[9,0,1,108.61,3],[8,1,2,110.74,3],[8,1,0,110.79,3],[2,1,0,109.8,3],[10,2,3,112.02,3],[10,2,1,108.05,3],[3,2,1,110.24,3],[11,3,4,111.7,3],[11,3,2,107.29,3],[4,3,2,109.38,3],[12,4,5,108.73,3],[12,4,3,109.06,3],[5,4,3,113.89,3],[13,5,4,109.77,3],[14,6,8,123.46,3],[14,6,7,121.48,3],[8,6,7,115.06,3],[6,8,1,124.56,3],[4,12,0,113.21,3]],"t":[[3,2,1,0,-52.4,30,1],[3,4,12,0,64.1,30,1],[4,12,0,1,-63,30,1],[4,3,2,1,53.8,30,1],[12,0,1,2,55.6,30,1],[12,4,3,2,-58,30,1],[10,2,1,0,-175.1,30,1],[5,4,12,0,-171.2,30,1],[11,3,2,1,175.1,30,1],[9,0,1,2,174.4,30,1],[5,4,3,2,-179.7,30,1],[8,1,2,3,-175,30,1],[10,2,3,4,174.1,30,1],[9,0,12,4,178.2,30,1],[12,0,1,8,178.2,30,1],[12,4,3,11,-176.7,30,1],[6,8,1,0,112.3,30,3],[6,8,1,2,-125.6,30,3],[13,5,4,3,55.8,30,3],[11,3,4,5,61.7,30,1],[9,0,1,8,-62.9,30,1],[10,2,1,8,62.3,30,1],[11,3,2,10,-64.5,30,1],[13,5,4,12,-66,30,3]],"c":[[0,1,9,12,2.311],[1,8,2,0,2.492],[2,10,1,3,2.449],[3,11,2,4,-2.531],[4,12,3,5,-2.41]],"p":[[[1,6,7,8,14],0.02]]},"MAN":{"g":"D-saccharide","a":["C1","C2","C3","C4","C5","C6","O1","O2","O3","O4","O5","O6"],"e":["C","C","C","C","C","C","O","O","O","O","O","O"],"b":[[0,1,1.526,0.02],[0,6,1.392,0.02],[0,10,1.399,0.02],[1,2,1.525,0.02],[1,7,1.407,0.02],[2,3,1.524,0.02],[2,8,1.408,0.02],[3,4,1.533,0.02],[3,9,1.412,0.02],[4,5,1.514,0.02],[4,10,1.418,0.02],[5,11,1.407,0.02]],"n":[[10,0,6,112.88,3],[10,0,1,111.43,3],[6,0,1,107.4,3],[7,1,2,111.77,3],[7,1,0,106.8,3],[2,1,0,109.89,3],[8,2,3,111.95,3],[8,2,1,107.58,3],[3,2,1,110.34,3],[9,3,4,111.79,3],[9,3,2,107.06,3],[4,3,2,109.55,3],[10,4,5,107.28,3],[10,4,3,110.2,3],[5,4,3,111.68,3],[11,5,4,109.08,3],[4,10,0,115.81,3]],"t":[[3,2,1,0,-53.6,30,1],[3,4,10,0,58.3,30,1],[4,10,0,1,-57.6,30,1],[4,3,2,1,54.8,30,1],[10,0,1,2,53.6,30,1],[10,4,3,2,-55.2,30,1],[8,2,1,0,-176,30,1],[5,4,10,0,-179.9,30,1],[9,3,2,1,176.1,30,1],[6,0,1,2,-70.5,30,1],[5,4,3,2,-174.3,30,1],[7,1,2,3,64.8,30,1],[8,2,3,4,174.5,30,1],[6,0,10,4,63.3,30,1],[10,0,1,7,-67.8,30,1],[10,4,3,9,-173.7,30,1],[11,5,4,3,-175.7,30,3],[9,3,4,5,67.2,30,1],[7,1,0,6,168.1,30,1],[8,2,1,7,-57.6,30,1],[9,3,2,8,-64.1,30,1],[11,5,4,10,63.5,30,3]],"c":[[0,1,6,10,-2.186],[1,7,0,2,2.516],[2,8,1,3,2.47],[3,9,4,2,2.537],[4,10,3,5,-2.507]],"p":[]},"BMA":{"g":"D-saccharide","a":["C1","C2","C3","C4","C5","C6","O1","O2","O3","O4","O5","O6"],"e":["C","C","C","C","C","C","O","O","O","O","O","O"],"b":[[0,1,1.519,0.02],[0,6,1.383,0.02],[0,10,1.41,0.02],[1,2,1.544,0.02],[1,7,1.402,0.02],[2,3,1.541,0.02],[2,8,1.406,0.02],[3,4,1.528,0.02],[3,9,1.415,0.02],[4,5,1.526,0.02],[4,10,1.417,0.02],[5,11,1.411,0.02]],"n":[[10,0,6,107.68,3],[10,0,1,111.45,3],[6,0,1,108.98,3],[7,1,2,112.95,3],[7,1,0,108.4,3],[2,1,0,108.78,3],[8,2,3,113.17,3],[8,2,1,106.67,3],[3,2,1,113.26,3],[9,3,4,110.73,3],[9,3,2,105.79,3],[4,3,2,113.64,3],[10,4,5,109.44,3],[10,4,3,113.24,3],[5,4,3,113.26,3],[11,5,4,107.65,3],[4,10,0,118.82,3]],"t":[[3,2,1,0,-25.9,30,1],[3,4,10,0,-11.7,30,1],[4,10,0,1,-44.2,30,1],[4,3,2,1,-25.9,30,1],[10,0,1,2,63,30,1],[10,4,3,2,47.6,30,1],[8,2,1,0,-151.1,30,1],[5,4,10,0,115.7,30,1],[9,3,2,1,95.7,30,1],[6,0,1,2,-178.3,30,1],[5,4,3,2,-77.8,30,1],[7,1,2,3,94.5,30,1],[8,2,3,4,95.6,30,1],[6,0,10,4,-163.7,30,1],[10,0,1,7,-60.1,30,1],[10,4,3,9,-71.3,30,1],[11,5,4,3,-68.5,30,3],[9,3,4,5,163.3,30,1],[7,1,0,6,58.6,30,1],[8,2,1,7,-30.7,30,1],[9,3,2,8,-142.7,30,1],[11,5,4,10,164.1,30,3]],"c":[[0,1,6,10,2.287],[1,7,0,2,2.473],[2,8,1,3,2.407],[3,9,4,2,2.499],[4,10,3,5,-2.274]],"p":[]},"FUC":{"g":"L-saccharide","a":["C1","C2","C3","C4","C5","C6","O1","O2","O3","O4","O5"],"e":["C","C","C","C","C","C","O","O","O","O","O"],"b":[[0,1,1.528,0.02],[0,6,1.392,0.02],[0,10,1.4,0.02],[1,2,1.526,0.02],[1,7,1.404,0.02],[2,3,1.529,0.02],[2,8,1.407,0.02],[3,4,1.531,0.02],[3,9,1.407,0.02],[4,5,1.515,0.02],[4,10,1.423,0.02]],"n":[[10,0,6,112.7,3],[10,0,1,110.44,3],[6,0,1,108.55,3],[7,1,2,112.59,3],[7,1,0,108.24,3],[2,1,0,110.17,3],[8,2,3,113.24,3],[8,2,1,107.47,3],[3,2,1,109.87,3],[9,3,4,112.85,3],[9,3,2,108.47,3],[4,3,2,108.49,3],[10,4,5,107.3,3],[10,4,3,110.78,3],[5,4,3,113.23,3],[4,10,0,115.58,3]],"t":[[3,2,1,0,55.3,30,1],[3,4,10,0,-59.1,30,1],[4,10,0,1,57.7,30,1],[4,3,2,1,-55.6,30,1],[10,0,1,2,-54.6,30,1],[10,4,3,2,56,30,1],[8,2,1,0,178.9,30,1],[5,4,10,0,176.8,30,1],[9,3,2,1,67.3,30,1],[6,0,1,2,69.4,30,1],[5,4,3,2,176.6,30,1],[7,1,2,3,176.3,30,1],[8,2,3,4,-175.8,30,1],[6,0,10,4,-63.9,30,1],[10,0,1,7,-178.1,30,1],[10,4,3,9,-64.2,30,1],[9,3,4,5,56.4,30,1],[7,1,0,6,-54.1,30,1],[8,2,1,7,-60.1,30,1],[9,3,2,8,-52.9,30,1]],"c":[[0,1,6,10,2.193],[1,7,0,2,2.434],[2,8,1,3,-2.453],[3,9,4,2,2.487],[4,10,3,5,2.441]],"p":[]},"GAL":{"g":"D-saccharide","a":["C1","C2","C3","C4","C5","C6","O1","O2","O3","O4","O5","O6"],"e":["C","C","C","C","C","C","O","O","O","O","O","O"],"b":[[0,1,1.525,0.02],[0,6,1.378,0.02],[0,10,1.407,0.02],[1,2,1.526,0.02],[1,7,1.405,0.02],[2,3,1.527,0.02],[2,8,1.406,0.02],[3,4,1.532,0.02],[3,9,1.407,0.02],[4,5,1.513,0.02],[4,10,1.412,0.02],[5,11,1.407,0.02]],"n":[[10,0,6,108.35,3],[10,0,1,110.03,3],[6,0,1,109.09,3],[7,1,2,111.25,3],[7,1,0,108.08,3],[2,1,0,108.75,3],[8,2,3,113.26,3],[8,2,1,107.49,3],[3,2,1,111.08,3],[9,3,4,112.6,3],[9,3,2,108.61,3],[4,3,2,107.77,3],[10,4,5,108.46,3],[10,4,3,110.31,3],[5,4,3,112.44,3],[11,5,4,109.08,3],[4,10,0,113.63,3]],"t":[[3,2,1,0,-54.7,30,1],[3,4,10,0,62.9,30,1],[4,10,0,1,-62.2,30,1],[4,3,2,1,54.7,30,1],[10,0,1,2,56.4,30,1],[10,4,3,2,-57,30,1],[8,2,1,0,-179.1,30,1],[5,4,10,0,-173.5,30,1],[9,3,2,1,-67.6,30,1],[6,0,1,2,175.1,30,1],[5,4,3,2,-178.2,30,1],[7,1,2,3,-173.7,30,1],[8,2,3,4,175.8,30,1],[6,0,10,4,178.6,30,1],[10,0,1,7,177.3,30,1],[10,4,3,9,62.8,30,1],[11,5,4,3,-172.5,30,3],[9,3,4,5,-58.4,30,1],[7,1,0,6,-64,30,1],[8,2,1,7,61.9,30,1],[9,3,2,8,53.5,30,1],[11,5,4,10,65.2,30,3]],"c":[[0,1,6,10,2.302],[1,7,0,2,-2.526],[2,8,1,3,2.405],[3,9,4,2,-2.512],[4,10,3,5,-2.426]],"p":[]},"GLC":{"g":"D-saccharide","a":["C1","C2","C3","C4","C5","C6","O1","O2","O3","O4","O5","O6"],"e":["C","C","C","C","C","C","O","O","O","O","O","O"],"b":[[0,1,1.532,0.02],[0,6,1.389,0.02],[0,10,1.402,0.02],[1,2,1.528,0.02],[1,7,1.402,0.02],[2,3,1.527,0.02],[2,8,1.412,0.02],[3,4,1.529,0.02],[3,9,1.405,0.02],[4,5,1.521,0.02],[4,10,1.415,0.02],[5,11,1.407,0.02]],"n":[[10,0,6,112.95,3],[10,0,1,109.18,3],[6,0,1,114.15,3],[7,1,2,112.44,3],[7,1,0,108.43,3],[2,1,0,111.1,3],[8,2,3,112.28,3],[8,2,1,111.34,3],[3,2,1,110.42,3],[9,3,4,108.25,3],[9,3,2,111.7,3],[4,3,2,109.22,3],[10,4,5,107.39,3],[10,4,3,109.68,3],[5,4,3,112.19,3],[11,5,4,113.12,3],[4,10,0,116.1,3]],"t":[[3,2,1,0,-52.6,30,1],[3,4,10,0,61.9,30,1],[4,10,0,1,-59.7,30,1],[4,3,2,1,53.5,30,1],[10,0,1,2,53.3,30,1],[10,4,3,2,-56.1,30,1],[8,2,1,0,-178.1,30,1],[5,4,10,0,-176,30,1],[9,3,2,1,173.2,30,1],[6,0,1,2,-74.2,30,1],[5,4,3,2,-175.3,30,1],[7,1,2,3,-174.4,30,1],[8,2,3,4,178.4,30,1],[6,0,10,4,68.5,30,1],[10,0,1,7,177.3,30,1],[10,4,3,9,-177.9,30,1],[11,5,4,3,-176.6,30,3],[9,3,4,5,62.9,30,1],[7,1,0,6,49.9,30,1],[8,2,1,7,60.2,30,1],[9,3,2,8,-61.9,30,1],[11,5,4,10,62.9,30,3]],"c":[[0,1,6,10,-2.041],[1,7,0,2,-2.407],[2,8,1,3,2.343],[3,9,4,2,2.5],[4,10,3,5,-2.503]],"p":[]},"BGC":{"g":"D-saccharide","a":["C2","C3","C4","C5","C6","C1","O1","O2","O3","O4","O5","O6"],"e":["C","C","C","C","C","C","O","O","O","O","O","O"],"b":[[0,1,1.522,0.02],[0,5,1.526,0.02],[0,7,1.406,0.02],[1,2,1.525,0.02],[1,8,1.408,0.02],[2,3,1.53,0.02],[2,9,1.406,0.02],[3,4,1.514,0.02],[3,10,1.411,0.02],[4,11,1.408,0.02],[5,6,1.379,0.02],[5,10,1.408,0.02]],"n":[[7,0,5,111.79,3],[7,0,1,107.46,3],[5,0,1,108.93,3],[8,1,2,107.37,3],[8,1,0,112.28,3],[2,1,0,110.9,3],[9,2,3,108.13,3],[9,2,1,111.32,3],[3,2,1,109.81,3],[10,3,4,108,3],[10,3,2,109.55,3],[4,3,2,111.92,3],[11,4,3,108.72,3],[10,5,6,108.62,3],[10,5,0,109.31,3],[6,5,0,108.77,3],[5,10,3,113.14,3]],"t":[[3,2,1,0,52.1,30,1],[3,10,5,0,-65,30,1],[10,5,0,1,58.1,30,1],[10,3,2,1,-55.1,30,1],[5,0,1,2,-53.3,30,1],[5,10,3,2,63.3,30,1],[9,2,1,0,171.8,30,1],[6,5,0,1,176.5,30,1],[4,3,2,1,-174.9,30,1],[7,0,1,2,-174.5,30,1],[8,1,2,3,175.1,30,1],[6,5,10,3,176.4,30,1],[5,10,3,4,-174.6,30,1],[8,1,0,5,-173.4,30,1],[10,5,0,7,176.7,30,1],[10,3,2,9,-176.8,30,1],[11,4,3,2,-176.4,30,3],[9,2,3,4,63.5,30,1],[7,0,5,6,-64.9,30,1],[8,1,0,7,65.4,30,1],[9,2,1,8,-65.2,30,1],[11,4,3,10,63,30,3]],"c":[[0,1,5,7,2.518],[1,8,0,2,2.444],[2,9,1,3,-2.497],[3,10,2,4,-2.481],[5,6,10,0,2.328]],"p":[]},"NAD":{"g":"ligand","a":["PA","O1A","O2A","O5B","C5B","C4B","O4B","C3B","O3B","C2B","O2B","C1B","N9A","C8A","N7A","C5A","C6A","N6A","N1A","C2A","N3A","C4A","O3","PN","O1N","O2N","O5D","C5D","C4D","O4D","C3D","O3D","C2D","O2D","C1D","N1N","C2N","C3N","C7N","O7N","N7N","C4N","C5N","C6N"],"e":["P","O","O","O","C","C","O","C","O","C","O","C","N","C","N","C","C","N","N","C","N","C","O","P","O","O","O","C","C","O","C","O","C","O","C","N","C","C","C","O","N","C","C","C"],"b":[[0,1,1.496,0.02],[0,2,1.491,0.02],[0,3,1.638,0.02],[0,22,1.653,0.02],[3,4,1.409,0.02],[4,5,1.522,0.02],[5,6,1.433,0.02],[5,7,1.523,0.02],[6,11,1.402,0.02],[7,8,1.407,0.02],[7,9,1.524,0.02],[9,10,1.394,0.02],[9,11,1.534,0.02],[11,12,1.441,0.02],[12,13,1.37,0.02],[12,21,1.367,0.02],[13,14,1.298,0.02],[14,15,1.372,0.02],[15,16,1.407,0.02],[15,21,1.386,0.02],[16,17,1.334,0.02],[16,18,1.338,0.02],[18,19,1.33,0.02],[19,20,1.322,0.02],[20,21,1.33,0.02],[22,23,1.633,0.02],[23,24,1.506,0.02],[23,25,1.495,0.02],[23,26,1.637,0.02],[26,27,1.41,0.02],[27,28,1.511,0.02],[28,29,1.445,0.02],[28,30,1.531,0.02],[29,34,1.376,0.02],[30,31,1.405,0.02],[30,32,1.531,0.02],[32,33,1.393,0.02],[32,34,1.528,0.02],[34,35,1.481,0.02],[35,36,1.341,0.02],[35,43,1.342,0.02],[36,37,1.381,0.02],[37,38,1.505,0.02],[37,41,1.39,0.02],[38,39,1.223,0.02],[38,40,1.328,0.02],[41,42,1.384,0.02],[42,43,1.373,0.02]],"n":[[22,0,3,101.67,3],[22,0,2,110.52,3],[3,0,2,105.67,3],[22,0,1,104.48,3],[3,0,1,109.98,3],[2,0,1,122.64,3],[4,3,0,120.42,3],[5,4,3,109.41,3],[7,5,6,105.96,3],[7,5,4,114.14,3],[6,5,4,108.38,3],[11,6,5,110.4,3],[9,7,8,111.39,3],[9,7,5,101.01,3],[8,7,5,108.12,3],[11,9,10,113.98,3],[11,9,7,100.88,3],[10,9,7,111.85,3],[12,11,9,114.24,3],[12,11,6,109.43,3],[9,11,6,105.72,3],[21,12,13,106.11,3],[21,12,11,126.46,3],[13,12,11,127.4,3],[14,13,12,113.49,3],[15,14,13,104.39,3],[21,15,16,116.3,3],[21,15,14,110.81,3],[16,15,14,132.88,3],[18,16,17,119.35,3],[18,16,15,117.89,3],[17,16,15,122.75,3],[19,18,16,119.17,3],[20,19,18,128.43,3],[21,20,19,111.69,3],[20,21,15,126.51,3],[20,21,12,128.29,3],[15,21,12,105.2,3],[23,22,0,126.5,3],[26,23,25,110.54,3],[26,23,24,105.23,3],[25,23,24,120.02,3],[26,23,22,98,3],[25,23,22,111.12,3],[24,23,22,109.54,3],[27,26,23,121.3,3],[28,27,26,110.74,3],[30,28,29,106.07,3],[30,28,27,114.56,3],[29,28,27,110.41,3],[34,29,28,109.56,3],[32,30,31,110.66,3],[32,30,28,102.17,3],[31,30,28,108.31,3],[34,32,33,110.62,3],[34,32,30,99.72,3],[33,32,30,115.06,3],[35,34,32,110.95,3],[35,34,29,110.88,3],[32,34,29,105.82,3],[43,35,36,121.78,3],[43,35,34,116.14,3],[36,35,34,121.89,3],[37,36,35,119.94,3],[41,37,38,118.46,3],[41,37,36,119.04,3],[38,37,36,122.45,3],[40,38,39,125.54,3],[40,38,37,115.68,3],[39,38,37,118.76,3],[42,41,37,119.68,3],[43,42,41,119.01,3],[42,43,35,120.53,3]],"t":[[39,38,37,36,-140.4,30,2],[5,4,3,0,123.7,30,3],[28,27,26,23,114.6,30,3],[24,23,22,0,90.3,30,3],[22,0,3,4,55.9,30,3],[9,11,6,5,-15.6,30,1],[12,11,6,5,-139.1,30,1],[11,9,7,5,-38.7,30,1],[9,7,5,6,31,30,1],[7,9,11,6,34.4,30,1],[13,12,11,6,56.1,30,2],[21,12,11,6,-121.7,30,2],[11,6,5,7,-9.9,30,1],[12,11,9,7,154.8,30,1],[13,12,11,9,-62.1,30,2],[21,12,11,9,120,30,2],[32,34,29,28,-28.3,30,1],[35,34,29,28,-148.7,30,1],[34,32,30,28,-35.9,30,1],[32,30,28,29,21.3,30,1],[30,32,34,29,40.3,30,1],[36,35,34,29,26.1,30,2],[43,35,34,29,-158.8,30,2],[34,29,28,30,4.1,30,1],[35,34,32,30,160.7,30,1],[36,35,34,32,-91.2,30,2],[43,35,34,32,83.9,30,2],[11,6,5,4,113,30,1],[9,7,5,4,-88.1,30,1],[10,9,7,5,-160.2,30,1],[8,7,5,6,-86,30,1],[10,9,11,6,154.5,30,1],[11,9,7,8,75.9,30,1],[12,11,9,10,-85.2,30,1],[34,29,28,27,128.8,30,1],[32,30,28,27,-100.7,30,1],[33,32,30,28,-154.2,30,1],[31,30,28,29,-95.5,30,1],[33,32,34,29,161.9,30,1],[34,32,30,31,79.2,30,1],[35,34,32,33,-77.7,30,1],[6,5,4,3,173.1,30,3],[7,5,4,3,-69.1,30,3],[8,7,5,4,154.8,30,1],[10,9,7,8,-45.6,30,1],[29,28,27,26,-66.2,30,3],[30,28,27,26,53.4,30,3],[31,30,28,27,142.5,30,1],[33,32,30,31,-39.1,30,1],[23,22,0,1,-176.3,30,3],[23,22,0,2,-42.6,30,2],[23,22,0,3,69.3,30,3],[27,26,23,22,96,30,3],[27,26,23,24,-151.2,30,3],[27,26,23,25,-20.2,30,2]],"c":[[5,4,6,7,-2.545],[7,8,5,9,2.714],[9,10,7,11,2.532],[11,6,12,9,-2.347],[28,27,29,30,-2.476],[30,31,28,32,2.727],[32,33,30,34,2.561],[34,29,35,32,-2.415]],"p":[[[34,35,36,37,38,41,42,43],0.02],[[11,12,13,14,15,16,17,18,19,20,21],0.02],[[37,38,39,40],0.02]]},"NAP":{"g":"ligand","a":["PA","O1A","O2A","O5B","C5B","C4B","O4B","C3B","O3B","C2B","O2B","C1B","N9A","C8A","N7A","C5A","C6A","N6A","N1A","C2A","N3A","C4A","O3","PN","O1N","O2N","O5D","C5D","C4D","O4D","C3D","O3D","C2D","O2D","C1D","N1N","C2N","C3N","C7N","O7N","N7N","C4N","C5N","C6N","P2B","O1X","O2X","O3X"],"e":["P","O","O","O","C","C","O","C","O","C","O","C","N","C","N","C","C","N","N","C","N","C","O","P","O","O","O","C","C","O","C","O","C","O","C","N","C","C","C","O","N","C","C","C","P","O","O","O"],"b":[[0,1,1.494,0.02],[0,2,1.498,0.02],[0,3,1.638,0.02],[0,22,1.647,0.02],[3,4,1.411,0.02],[4,5,1.524,0.02],[5,6,1.426,0.02],[5,7,1.543,0.02],[6,11,1.4,0.02],[7,8,1.398,0.02],[7,9,1.542,0.02],[9,10,1.391,0.02],[9,11,1.528,0.02],[10,44,1.736,0.02],[11,12,1.457,0.02],[12,13,1.371,0.02],[12,21,1.366,0.02],[13,14,1.301,0.02],[14,15,1.37,0.02],[15,16,1.406,0.02],[15,21,1.385,0.02],[16,17,1.335,0.02],[16,18,1.337,0.02],[18,19,1.331,0.02],[19,20,1.321,0.02],[20,21,1.332,0.02],[22,23,1.643,0.02],[23,24,1.491,0.02],[23,25,1.496,0.02],[23,26,1.649,0.02],[26,27,1.403,0.02],[27,28,1.527,0.02],[28,29,1.447,0.02],[28,30,1.518,0.02],[29,34,1.375,0.02],[30,31,1.403,0.02],[30,32,1.532,0.02],[32,33,1.393,0.02],[32,34,1.533,0.02],[34,35,1.495,0.02],[35,36,1.337,0.02],[35,43,1.34,0.02],[36,37,1.379,0.02],[37,38,1.502,0.02],[37,41,1.39,0.02],[38,39,1.218,0.02],[38,40,1.336,0.02],[41,42,1.384,0.02],[42,43,1.374,0.02],[44,45,1.521,0.02],[44,46,1.518,0.02],[44,47,1.524,0.02]],"n":[[22,0,3,101.73,3],[22,0,2,104.94,3],[3,0,2,110.08,3],[22,0,1,111.13,3],[3,0,1,105.47,3],[2,0,1,121.77,3],[4,3,0,119.63,3],[5,4,3,109.11,3],[7,5,6,107.3,3],[7,5,4,113.65,3],[6,5,4,108.54,3],[11,6,5,110.92,3],[9,7,8,111.78,3],[9,7,5,103.11,3],[8,7,5,114.14,3],[11,9,10,109.88,3],[11,9,7,102.78,3],[10,9,7,106.96,3],[44,10,9,117.19,3],[12,11,9,113.75,3],[12,11,6,111.26,3],[9,11,6,106.03,3],[21,12,13,105.78,3],[21,12,11,124.31,3],[13,12,11,129.84,3],[14,13,12,113.63,3],[15,14,13,104.35,3],[21,15,16,116.44,3],[21,15,14,110.7,3],[16,15,14,132.86,3],[18,16,17,119.3,3],[18,16,15,117.96,3],[17,16,15,122.73,3],[19,18,16,119.04,3],[20,19,18,128.47,3],[21,20,19,111.82,3],[20,21,15,126.26,3],[20,21,12,128.2,3],[15,21,12,105.53,3],[23,22,0,128.45,3],[26,23,25,109.2,3],[26,23,24,105.4,3],[25,23,24,122.51,3],[26,23,22,101.64,3],[25,23,22,105.36,3],[24,23,22,110.83,3],[27,26,23,121.57,3],[28,27,26,113.17,3],[30,28,29,104.76,3],[30,28,27,114.92,3],[29,28,27,108.16,3],[34,29,28,110.54,3],[32,30,31,110.55,3],[32,30,28,100.96,3],[31,30,28,108.03,3],[34,32,33,109.8,3],[34,32,30,100.48,3],[33,32,30,116.01,3],[35,34,32,110.76,3],[35,34,29,110.21,3],[32,34,29,107.32,3],[43,35,36,121.46,3],[43,35,34,117.2,3],[36,35,34,121.28,3],[37,36,35,120.63,3],[41,37,38,119.47,3],[41,37,36,118.78,3],[38,37,36,121.68,3],[40,38,39,124.74,3],[40,38,37,115.78,3],[39,38,37,119.47,3],[42,41,37,119.43,3],[43,42,41,119.25,3],[42,43,35,120.4,3],[47,44,46,115.7,3],[47,44,45,114.54,3],[46,44,45,115.8,3],[47,44,10,103.84,3],[46,44,10,100.14,3],[45,44,10,103.97,3]],"t":[[39,38,37,36,148.2,30,2],[40,38,37,36,-30.9,30,2],[41,37,38,39,-28.7,30,2],[41,37,38,40,152.2,30,2],[5,4,3,0,126.3,30,3],[45,44,10,9,57.4,30,3],[46,44,10,9,177.4,30,3],[47,44,10,9,-62.7,30,3],[28,27,26,23,-72.3,30,3],[24,23,22,0,-34,30,3],[25,23,22,0,-168.5,30,3],[26,23,22,0,77.6,30,3],[4,3,0,1,-179.6,30,3],[23,22,0,1,-43.2,30,3],[4,3,0,2,-46.6,30,3],[23,22,0,2,-176.6,30,3],[23,22,0,3,68.7,30,3],[22,0,3,4,64.3,30,2],[27,26,23,22,86.9,30,3],[27,26,23,24,-157.4,30,3],[27,26,23,25,-24.1,30,3],[9,11,6,5,25.6,30,1],[12,11,6,5,-98.6,30,1],[11,9,7,5,25.8,30,1],[9,7,5,6,-12.1,30,1],[7,9,11,6,-31.8,30,1],[13,12,11,6,80.9,30,2],[21,12,11,6,-95.6,30,2],[11,6,5,7,-8.3,30,1],[12,11,9,7,90.8,30,1],[13,12,11,9,-38.7,30,2],[21,12,11,9,144.7,30,2],[32,34,29,28,-9.3,30,1],[35,34,29,28,-130,30,1],[34,32,30,28,-38.4,30,1],[32,30,28,29,34.5,30,1],[30,32,34,29,30.5,30,1],[36,35,34,29,19.6,30,2],[43,35,34,29,-163.1,30,2],[34,29,28,30,-16.3,30,1],[35,34,32,30,150.9,30,1],[36,35,34,32,-99,30,2],[43,35,34,32,78.3,30,2],[11,6,5,4,114.9,30,1],[9,7,5,4,-132.1,30,1],[10,9,7,5,-89.9,30,1],[8,7,5,6,-133.5,30,1],[10,9,11,6,81.8,30,1],[11,9,7,8,148.9,30,1],[12,11,9,10,-155.6,30,1],[34,29,28,27,106.7,30,1],[32,30,28,27,-84,30,1],[33,32,30,28,-156.7,30,1],[31,30,28,29,-81.5,30,1],[33,32,34,29,153.2,30,1],[34,32,30,31,75.7,30,1],[35,34,32,33,-86.4,30,1],[6,5,4,3,-175.1,30,3],[7,5,4,3,-55.8,30,3],[8,7,5,4,106.5,30,1],[44,10,9,7,-159.5,30,3],[10,9,7,8,33.2,30,1],[44,10,9,11,89.6,30,3],[29,28,27,26,-176,30,3],[30,28,27,26,-59.4,30,3],[31,30,28,27,159.9,30,1],[33,32,30,31,-42.5,30,1]],"c":[[5,4,6,7,-2.54],[7,8,5,9,2.522],[9,10,7,11,2.755],[11,6,12,9,-2.31],[28,27,29,30,-2.584],[30,31,28,32,2.737],[32,33,30,34,2.546],[34,29,35,32,-2.428]],"p":[[[34,35,36,37,38,41,42,43],0.02],[[11,12,13,14,15,16,17,18,19,20,21],0.02],[[37,38,39,40],0.02]]},"FAD":{"g":"ligand","a":["PA","O1A","O2A","O5B","C5B","C4B","O4B","C3B","O3B","C2B","O2B","C1B","N9A","C8A","N7A","C5A","C6A","N6A","N1A","C2A","N3A","C4A","N1","C2","O2","N3","C4","O4","C4X","N5","C5X","C6","C7","C7M","C8","C8M","C9","C9A","N10","C10","C1'","C2'","O2'","C3'","O3'","C4'","O4'","C5'","O5'","P","O1P","O2P","O3P"],"e":["P","O","O","O","C","C","O","C","O","C","O","C","N","C","N","C","C","N","N","C","N","C","N","C","O","N","C","O","C","N","C","C","C","C","C","C","C","C","N","C","C","C","O","C","O","C","O","C","O","P","O","O","O"],"b":[[0,1,1.509,0.02],[0,2,1.494,0.02],[0,3,1.634,0.02],[0,52,1.633,0.02],[3,4,1.412,0.02],[4,5,1.524,0.02],[5,6,1.432,0.02],[5,7,1.525,0.02],[6,11,1.401,0.02],[7,8,1.408,0.02],[7,9,1.524,0.02],[9,10,1.394,0.02],[9,11,1.533,0.02],[11,12,1.44,0.02],[12,13,1.37,0.02],[12,21,1.366,0.02],[13,14,1.299,0.02],[14,15,1.372,0.02],[15,16,1.407,0.02],[15,21,1.386,0.02],[16,17,1.334,0.02],[16,18,1.338,0.02],[18,19,1.33,0.02],[19,20,1.321,0.02],[20,21,1.331,0.02],[22,23,1.358,0.02],[22,39,1.304,0.02],[23,24,1.215,0.02],[23,25,1.399,0.02],[25,26,1.362,0.02],[26,27,1.211,0.02],[26,28,1.481,0.02],[28,29,1.288,0.02],[28,39,1.44,0.02],[29,30,1.35,0.02],[30,31,1.406,0.02],[30,37,1.412,0.02],[31,32,1.37,0.02],[32,33,1.498,0.02],[32,34,1.42,0.02],[34,35,1.496,0.02],[34,36,1.38,0.02],[36,37,1.4,0.02],[37,38,1.377,0.02],[38,39,1.358,0.02],[38,40,1.465,0.02],[40,41,1.528,0.02],[41,42,1.402,0.02],[41,43,1.54,0.02],[43,44,1.412,0.02],[43,45,1.539,0.02],[45,46,1.408,0.02],[45,47,1.523,0.02],[47,48,1.415,0.02],[48,49,1.637,0.02],[49,50,1.492,0.02],[49,51,1.495,0.02],[49,52,1.66,0.02]],"n":[[52,0,3,103.1,3],[52,0,2,105.88,3],[3,0,2,110.6,3],[52,0,1,110.6,3],[3,0,1,104.1,3],[2,0,1,121.2,3],[4,3,0,119.98,3],[5,4,3,109.12,3],[7,5,6,106.1,3],[7,5,4,114.5,3],[6,5,4,108.45,3],[11,6,5,110.27,3],[9,7,8,111.27,3],[9,7,5,101.11,3],[8,7,5,108.04,3],[11,9,10,114.22,3],[11,9,7,100.66,3],[10,9,7,111.62,3],[12,11,9,114.14,3],[12,11,6,109.38,3],[9,11,6,105.66,3],[21,12,13,106.21,3],[21,12,11,126.57,3],[13,12,11,127.22,3],[14,13,12,113.4,3],[15,14,13,104.4,3],[21,15,16,116.29,3],[21,15,14,110.83,3],[16,15,14,132.87,3],[18,16,17,119.28,3],[18,16,15,117.92,3],[17,16,15,122.8,3],[19,18,16,119.12,3],[20,19,18,128.5,3],[21,20,19,111.66,3],[20,21,15,126.5,3],[20,21,12,128.35,3],[15,21,12,105.15,3],[39,22,23,119.84,3],[25,23,24,118.64,3],[25,23,22,118.66,3],[24,23,22,122.7,3],[26,25,23,126.69,3],[28,26,27,123.44,3],[28,26,25,113.15,3],[27,26,25,123.41,3],[39,28,29,124.17,3],[39,28,26,117.42,3],[29,28,26,118.41,3],[30,29,28,118.58,3],[37,30,31,119.98,3],[37,30,29,121.67,3],[31,30,29,118.36,3],[32,31,30,121.67,3],[34,32,33,120.57,3],[34,32,31,118.24,3],[33,32,31,121.19,3],[36,34,35,119.57,3],[36,34,32,120.81,3],[35,34,32,119.62,3],[37,36,34,121.14,3],[38,37,36,123.59,3],[38,37,30,118.25,3],[36,37,30,118.16,3],[40,38,39,117.65,3],[40,38,37,121.49,3],[39,38,37,120.85,3],[38,39,28,116.44,3],[38,39,22,119.31,3],[28,39,22,124.24,3],[41,40,38,111.97,3],[43,41,42,112.83,3],[43,41,40,109.3,3],[42,41,40,108.04,3],[45,43,44,109.91,3],[45,43,41,112.1,3],[44,43,41,107.12,3],[47,45,46,111.8,3],[47,45,43,111.16,3],[46,45,43,107.24,3],[48,47,45,108.78,3],[49,48,47,121.27,3],[52,49,51,104.64,3],[52,49,50,110.09,3],[51,49,50,122.5,3],[52,49,48,101.59,3],[51,49,48,110.27,3],[50,49,48,105.87,3],[49,52,0,130.34,3]],"t":[[41,40,38,37,94.9,30,3],[5,4,3,0,121.8,30,3],[48,49,52,0,61.8,30,1],[52,0,3,4,68,30,2],[9,11,6,5,-17.5,30,1],[12,11,6,5,-140.7,30,1],[11,9,7,5,-38.7,30,1],[9,7,5,6,30,30,1],[7,9,11,6,35.5,30,1],[13,12,11,6,56.7,30,2],[21,12,11,6,-122.9,30,2],[11,6,5,7,-8.1,30,1],[12,11,9,7,155.8,30,1],[13,12,11,9,-61.4,30,2],[21,12,11,9,119,30,2],[11,6,5,4,115.3,30,1],[9,7,5,4,-89.6,30,1],[10,9,7,5,-160.2,30,1],[8,7,5,6,-86.9,30,1],[10,9,11,6,155.3,30,1],[11,9,7,8,75.9,30,1],[12,11,9,10,-84.5,30,1],[27,26,25,23,180,30,1],[29,28,26,27,-1,30,1],[39,28,26,27,179.4,30,1],[6,5,4,3,173,30,3],[7,5,4,3,-68.8,30,3],[8,7,5,4,153.5,30,1],[10,9,7,8,-45.7,30,1],[42,41,40,38,-50.3,30,3],[43,41,40,38,-173.4,30,3],[49,52,0,1,-36.2,30,3],[49,52,0,2,-169.2,30,2],[49,52,0,3,74.6,30,3],[44,43,41,40,-57.4,30,3],[45,43,41,40,-178.1,30,3],[46,45,43,41,-56.7,30,3],[47,45,43,41,-179.2,30,3],[44,43,41,42,-177.6,30,3],[45,43,41,42,61.7,30,3],[48,47,45,43,-168.8,30,3],[46,45,43,44,-175.7,30,3],[47,45,43,44,61.8,30,3],[48,47,45,46,71.4,30,3],[50,49,48,47,-176.7,30,3],[51,49,48,47,-42.3,30,2],[52,49,48,47,68.3,30,3]],"c":[[5,4,6,7,-2.531],[7,8,5,9,2.722],[9,10,7,11,2.535],[11,6,12,9,-2.348],[41,40,42,43,2.48],[43,44,41,45,-2.55],[45,46,43,47,-2.48]],"p":[[[11,12,13,14,15,16,17,18,19,20,21],0.02],[[22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40],0.02]]},"FMN":{"g":"ligand","a":["N1","C2","O2","N3","C4","O4","C4A","N5","C5A","C6","C7","C7M","C8","C8M","C9","C9A","N10","C10","C1'","C2'","O2'","C3'","O3'","C4'","O4'","C5'","O5'","P","O1P","O2P","O3P"],"e":["N","C","O","N","C","O","C","N","C","C","C","C","C","C","C","C","N","C","C","C","O","C","O","C","O","C","O","P","O","O","O"],"b":[[0,1,1.359,0.02],[0,17,1.317,0.02],[1,2,1.227,0.02],[1,3,1.404,0.02],[3,4,1.368,0.02],[4,5,1.221,0.02],[4,6,1.485,0.02],[6,7,1.3,0.02],[6,17,1.443,0.02],[7,8,1.354,0.02],[8,9,1.41,0.02],[8,15,1.42,0.02],[9,10,1.372,0.02],[10,11,1.501,0.02],[10,12,1.425,0.02],[12,13,1.499,0.02],[12,14,1.382,0.02],[14,15,1.4,0.02],[15,16,1.382,0.02],[16,17,1.366,0.02],[16,18,1.473,0.02],[18,19,1.523,0.02],[19,20,1.431,0.02],[19,21,1.532,0.02],[21,22,1.41,0.02],[21,23,1.536,0.02],[23,24,1.434,0.02],[23,25,1.525,0.02],[25,26,1.418,0.02],[26,27,1.676,0.02],[27,28,1.542,0.02],[27,29,1.52,0.02],[27,30,1.516,0.02]],"n":[[17,0,1,119.47,3],[3,1,2,118.09,3],[3,1,0,118.83,3],[2,1,0,123.07,3],[4,3,1,126.69,3],[6,4,5,124.29,3],[6,4,3,113.24,3],[5,4,3,122.47,3],[17,6,7,123.94,3],[17,6,4,117.26,3],[7,6,4,118.81,3],[8,7,6,118.74,3],[15,8,9,119.5,3],[15,8,7,121.57,3],[9,8,7,118.93,3],[10,9,8,121.8,3],[12,10,11,120.55,3],[12,10,9,118.43,3],[11,10,9,121.02,3],[14,12,13,119.49,3],[14,12,10,120.56,3],[13,12,10,119.95,3],[15,14,12,121.24,3],[16,15,14,123.29,3],[16,15,8,118.25,3],[14,15,8,118.46,3],[18,16,17,117.86,3],[18,16,15,121.25,3],[17,16,15,120.89,3],[16,17,6,116.59,3],[16,17,0,118.91,3],[6,17,0,124.5,3],[19,18,16,112.28,3],[21,19,20,111.3,3],[21,19,18,111.16,3],[20,19,18,107.27,3],[23,21,22,111.26,3],[23,21,19,112.44,3],[22,21,19,109.71,3],[25,23,24,111.86,3],[25,23,21,112.28,3],[24,23,21,106.61,3],[26,25,23,112.25,3],[27,26,25,119.25,3],[30,27,29,115.53,3],[30,27,28,113.45,3],[29,27,28,112.53,3],[30,27,26,102.33,3],[29,27,26,106.55,3],[28,27,26,105.05,3]],"t":[[5,4,3,1,-180,30,1],[7,6,4,5,-0.7,30,1],[17,6,4,5,179.5,30,1],[19,18,16,15,96.1,30,3],[19,18,16,17,-84.3,30,3],[27,26,25,23,-121.8,30,3],[28,27,26,25,61.5,30,3],[29,27,26,25,-58.1,30,3],[30,27,26,25,-179.8,30,3]],"c":[[19,18,20,21,2.525],[21,22,19,23,-2.383],[23,24,21,25,-2.503]],"p":[[[3,4,5,6],0.02],[[0,1,2,3,4,6,7,8,9,10,11,12,13,14,15,16,17,18],0.02]]},"ATP":{"g":"ligand","a":["PG","O1G","O2G","O3G","PB","O1B","O2B","O3B","PA","O1A","O2A","O3A","O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'","N9","C8","N7","C5","C6","N6","N1","C2","N3","C4"],"e":["P","O","O","O","P","O","O","O","P","O","O","O","O","C","C","O","C","O","C","O","C","N","C","N","C","C","N","N","C","N","C"],"b":[[0,1,1.491,0.02],[0,2,1.533,0.032],[0,3,1.533,0.028],[0,7,1.6,0.028],[4,5,1.477,0.022],[4,6,1.529,0.022],[4,7,1.592,0.03],[4,11,1.592,0.011],[8,9,1.477,0.011],[8,10,1.529,0.022],[8,11,1.592,0.03],[8,12,1.579,0.011],[12,13,1.443,0.01],[13,14,1.508,0.015],[14,15,1.444,0.011],[14,16,1.526,0.011],[15,20,1.416,0.013],[16,17,1.423,0.011],[16,18,1.531,0.012],[18,19,1.423,0.013],[18,20,1.531,0.012],[20,21,1.459,0.014],[21,22,1.37,0.012],[21,30,1.374,0.01],[22,23,1.31,0.01],[23,24,1.387,0.01],[24,25,1.409,0.01],[24,30,1.388,0.01],[25,26,1.337,0.011],[25,27,1.35,0.014],[27,28,1.334,0.01],[28,29,1.334,0.011],[29,30,1.338,0.011]],"n":[[7,0,3,104.48,1.14],[7,0,2,104.48,1.14],[3,0,2,108.7,2.79],[7,0,1,110.47,1.64],[3,0,1,113.32,2.53],[2,0,1,113.32,2.53],[11,4,7,101.57,1.54],[11,4,6,106.94,1.88],[7,4,6,106.94,1.88],[11,4,5,111.24,2.72],[7,4,5,111.24,2.72],[6,4,5,114.42,3.53],[4,7,0,139.87,1],[12,8,11,102.67,2.38],[12,8,10,108.07,2.65],[11,8,10,106.94,1.88],[12,8,9,110.65,3.49],[11,8,9,111.24,2.72],[10,8,9,114.42,3.53],[8,11,4,136.83,1],[13,12,8,121.27,1],[14,13,12,108.83,2.33],[16,14,15,105.22,1.3],[16,14,13,115.19,1.76],[15,14,13,109.53,1.44],[20,15,14,109.4,1.61],[18,16,17,111.83,2.67],[18,16,14,102.49,1],[17,16,14,111.06,2.5],[20,18,19,110.58,2.79],[20,18,16,101.56,1.19],[19,18,16,111.83,2.67],[21,20,18,114.08,1.53],[21,20,15,108.36,1.26],[18,20,15,106.53,1.18],[30,21,22,105.72,1],[30,21,20,126.88,1.8],[22,21,20,126.78,1.94],[23,22,21,114.08,1],[24,23,22,103.68,1],[30,24,25,116.99,1],[30,24,23,110.69,1],[25,24,23,132.07,1.18],[27,25,26,118.11,1.23],[27,25,24,117.6,1],[26,25,24,123.59,1.08],[28,27,25,118.58,1.05],[29,28,27,128.69,1],[30,29,28,112.03,2.34],[29,30,24,126.8,1],[29,30,21,127.04,1.15],[24,30,21,105.76,1]],"t":[[14,13,12,8,-180,30,3],[5,4,7,0,-60,30,2],[9,8,11,4,60,30,2],[18,20,15,14,-40.4,30,1],[21,20,15,14,-159.4,30,1],[20,18,16,14,0.2,30,1],[18,16,14,15,-24.1,30,1],[16,18,20,15,23.8,30,1],[22,21,20,15,27.1,30,2],[30,21,20,15,-153,30,2],[20,15,14,16,40.5,30,1],[21,20,18,16,142.8,30,1],[22,21,20,18,-88.5,30,2],[30,21,20,18,91.4,30,2],[20,15,14,13,159.5,30,1],[18,16,14,13,-142.9,30,1],[19,18,16,14,-118.8,30,1],[17,16,14,15,-142.8,30,1],[19,18,20,15,142.6,30,1],[20,18,16,17,118.9,30,1],[21,20,18,19,-98.5,30,1],[15,14,13,12,61.5,30,3],[16,14,13,12,176.9,30,3],[17,16,14,13,98.3,30,1],[19,18,16,17,-0.1,30,1],[4,7,0,1,60,30,3],[4,7,0,2,-180,30,2],[4,7,0,3,-60,30,2],[8,11,4,5,60,30,3],[8,11,4,6,-60,30,2],[8,11,4,7,180,30,3],[13,12,8,9,-60,30,3],[13,12,8,10,60,30,2],[13,12,8,11,-180,30,3]],"c":[[14,13,15,16,-2.494],[16,17,14,18,2.635],[18,19,16,20,2.68],[20,15,21,18,-2.409]],"p":[[[20,21,22,23,24,25,26,27,28,29,30],0.02]]},"ADP":{"g":"non-polymer","a":["O2A","PA","O1A","O3A","PB","O3B","O2B","O1B","O5'","C5'","C4'","C3'","O3'","C2'","O2'","C1'","O4'","N9","C4","C5","N7","C8","N3","C2","N1","C6","N6"],"e":["O","P","O","O","P","O","O","O","O","C","C","C","O","C","O","C","O","N","C","C","N","C","N","C","N","C","N"],"b":[[7,4,1.51,0.02],[6,4,1.51,0.02],[5,4,1.51,0.02],[4,3,1.61,0.02],[2,1,1.51,0.02],[1,0,1.51,0.02],[3,1,1.61,0.02],[8,1,1.61,0.02],[9,8,1.426,0.02],[10,9,1.524,0.02],[10,16,1.426,0.02],[11,10,1.524,0.02],[16,15,1.426,0.02],[12,11,1.432,0.02],[13,11,1.524,0.02],[14,13,1.432,0.02],[15,13,1.524,0.02],[17,15,1.485,0.02],[17,21,1.337,0.02],[18,17,1.337,0.02],[21,20,1.35,0.02],[20,19,1.35,0.02],[19,25,1.49,0.02],[19,18,1.49,0.02],[26,25,1.355,0.02],[25,24,1.35,0.02],[24,23,1.337,0.02],[23,22,1.337,0.02],[22,18,1.355,0.02]],"n":[[0,1,2,119.9,3],[0,1,3,108.2,3],[0,1,8,108.2,3],[2,1,3,108.2,3],[2,1,8,108.2,3],[3,1,8,102.6,3],[1,3,4,120.5,3],[3,4,5,108.2,3],[3,4,6,108.2,3],[3,4,7,108.2,3],[5,4,6,119.9,3],[5,4,7,119.9,3],[6,4,7,119.9,3],[1,8,9,120.5,3],[8,9,10,109.47,3],[9,10,11,111,3],[9,10,16,109.47,3],[11,10,16,109.47,3],[10,11,12,109.47,3],[10,11,13,111,3],[12,11,13,109.47,3],[11,13,14,109.47,3],[11,13,15,111,3],[14,13,15,109.47,3],[13,15,16,109.47,3],[13,15,17,109.47,3],[16,15,17,109.47,3],[15,16,10,111.8,3],[15,17,18,126,3],[15,17,21,126,3],[18,17,21,108,3],[17,18,19,108,3],[17,18,22,132,3],[19,18,22,120,3],[18,19,20,108,3],[18,19,25,120,3],[20,19,25,132,3],[19,20,21,108,3],[20,21,17,108,3],[18,22,23,120,3],[22,23,24,120,3],[23,24,25,120,3],[24,25,26,120,3],[24,25,19,120,3],[26,25,19,120,3]],"t":[[0,1,3,4,60,20,1],[1,3,4,7,60,20,1],[0,1,8,9,-60,20,1],[1,8,9,10,180,20,1],[8,9,10,11,176.9,20,3],[9,10,16,15,150,20,1],[9,10,11,13,-150,20,3],[10,11,13,15,0,20,3],[11,13,15,17,150,20,3],[13,15,16,10,-30,20,1],[13,15,17,18,91.5,20,1]],"c":[[10,9,16,11,-2.5],[11,10,12,13,-2.51],[13,11,14,15,-2.51],[15,16,13,17,2.484]],"p":[[[17,15,21,18,20,19,25,24,23,22,26],0.02]]},"ANP":{"g":"ligand","a":["PG","O1G","O2G","O3G","PB","O1B","O2B","N3B","PA","O1A","O2A","O3A","O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'","N9","C8","N7","C5","C6","N6","N1","C2","N3","C4"],"e":["P","O","O","O","P","O","O","N","P","O","O","O","O","C","C","O","C","O","C","O","C","N","C","N","C","C","N","N","C","N","C"],"b":[[0,1,1.53,0.02],[0,2,1.53,0.02],[0,3,1.528,0.02],[0,7,1.795,0.02],[4,5,1.501,0.02],[4,6,1.508,0.02],[4,7,1.669,0.02],[4,11,1.7,0.02],[8,9,1.494,0.02],[8,10,1.518,0.02],[8,11,1.613,0.02],[8,12,1.655,0.02],[12,13,1.409,0.02],[13,14,1.516,0.02],[14,15,1.431,0.02],[14,16,1.532,0.02],[15,20,1.394,0.02],[16,17,1.386,0.02],[16,18,1.52,0.02],[18,19,1.399,0.02],[18,20,1.542,0.02],[20,21,1.459,0.02],[21,22,1.369,0.02],[21,30,1.363,0.02],[22,23,1.302,0.02],[23,24,1.37,0.02],[24,25,1.405,0.02],[24,30,1.387,0.02],[25,26,1.34,0.02],[25,27,1.336,0.02],[27,28,1.331,0.02],[28,29,1.321,0.02],[29,30,1.332,0.02]],"n":[[7,0,3,105.24,3],[7,0,2,101.05,3],[3,0,2,114.34,3],[7,0,1,106.28,3],[3,0,1,113.82,3],[2,0,1,114.42,3],[11,4,7,101.56,3],[11,4,6,105.57,3],[7,4,6,112.77,3],[11,4,5,103.4,3],[7,4,5,111.06,3],[6,4,5,120.08,3],[4,7,0,126.95,3],[12,8,11,98.09,3],[12,8,10,108.82,3],[11,8,10,109.52,3],[12,8,9,105.07,3],[11,8,9,112.67,3],[10,8,9,120.18,3],[8,11,4,125.41,3],[13,12,8,120.74,3],[14,13,12,112.71,3],[16,14,15,103.81,3],[16,14,13,116.03,3],[15,14,13,111.13,3],[20,15,14,110.47,3],[18,16,17,115.55,3],[18,16,14,101.18,3],[17,16,14,114.61,3],[20,18,19,111.23,3],[20,18,16,99.67,3],[19,18,16,109.37,3],[21,20,18,112.01,3],[21,20,15,108.85,3],[18,20,15,107.09,3],[30,21,22,106.24,3],[30,21,20,125.38,3],[22,21,20,128.35,3],[23,22,21,113.3,3],[24,23,22,104.43,3],[30,24,25,116.21,3],[30,24,23,110.72,3],[25,24,23,133.07,3],[27,25,26,119.21,3],[27,25,24,118.06,3],[26,25,24,122.71,3],[28,27,25,119.17,3],[29,28,27,128.39,3],[30,29,28,111.69,3],[29,30,24,126.48,3],[29,30,21,128.22,3],[24,30,21,105.3,3]],"t":[[14,13,12,8,-98.4,30,3],[5,4,7,0,-35.1,30,1],[4,7,0,1,-37.5,30,3],[9,8,11,4,-83.1,30,1],[18,20,15,14,6.8,30,1],[21,20,15,14,-114.5,30,1],[20,18,16,14,40.2,30,1],[18,16,14,15,-37.9,30,1],[16,18,20,15,-30.2,30,1],[22,21,20,15,22,30,2],[30,21,20,15,-160.2,30,2],[20,15,14,16,19.6,30,1],[21,20,18,16,89.1,30,1],[22,21,20,18,-96.2,30,2],[30,21,20,18,81.6,30,2],[20,15,14,13,145,30,1],[18,16,14,13,-160.2,30,1],[19,18,16,14,-76.5,30,1],[17,16,14,15,-163,30,1],[19,18,20,15,85.1,30,1],[20,18,16,17,164.6,30,1],[21,20,18,19,-155.6,30,1],[15,14,13,12,-72.9,30,3],[16,14,13,12,45.4,30,3],[17,16,14,13,74.8,30,1],[19,18,16,17,47.9,30,1],[8,11,4,5,158.5,30,3],[8,11,4,6,31.6,30,2],[8,11,4,7,-86.3,30,3],[13,12,8,9,152.4,30,3],[13,12,8,10,22.5,30,2],[13,12,8,11,-91.4,30,3]],"c":[[14,13,15,16,-2.453],[16,17,14,18,2.357],[18,19,16,20,2.724],[20,15,21,18,-2.424]],"p":[[[20,21,22,23,24,25,26,27,28,29,30],0.02]]},"SAM":{"g":"ligand","a":["N","CA","C","O","OXT","CB","CG","SD","CE","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'","N9","C8","N7","C5","C6","N6","N1","C2","N3","C4"],"e":["N","C","C","O","O","C","C","S","C","C","C","O","C","O","C","O","C","N","C","N","C","C","N","N","C","N","C"],"b":[[0,1,1.451,0.02],[1,2,1.543,0.02],[1,5,1.542,0.02],[2,3,1.24,0.02],[2,4,1.256,0.02],[5,6,1.52,0.02],[6,7,1.82,0.02],[7,8,1.794,0.02],[7,9,1.811,0.02],[9,10,1.514,0.02],[10,11,1.417,0.02],[10,12,1.53,0.02],[11,16,1.398,0.02],[12,13,1.393,0.02],[12,14,1.532,0.02],[14,15,1.4,0.02],[14,16,1.541,0.02],[16,17,1.452,0.02],[17,18,1.37,0.02],[17,26,1.369,0.02],[18,19,1.298,0.02],[19,20,1.37,0.02],[20,21,1.407,0.02],[20,26,1.388,0.02],[21,22,1.333,0.02],[21,23,1.337,0.02],[23,24,1.329,0.02],[24,25,1.322,0.02],[25,26,1.333,0.02]],"n":[[5,1,2,109.46,3],[5,1,0,112.57,3],[2,1,0,112.08,3],[4,2,3,126.77,3],[4,2,1,115.2,3],[3,2,1,117.97,3],[6,5,1,115.9,3],[7,6,5,110.81,3],[9,7,8,102.37,3],[9,7,6,99.72,3],[8,7,6,102.13,3],[10,9,7,111.77,3],[12,10,11,105.63,3],[12,10,9,112.02,3],[11,10,9,109.68,3],[16,11,10,111.38,3],[14,12,13,116.14,3],[14,12,10,101.62,3],[13,12,10,109.88,3],[16,14,15,110.47,3],[16,14,12,101.74,3],[15,14,12,108.13,3],[17,16,14,114.88,3],[17,16,11,109.78,3],[14,16,11,107,3],[26,17,18,106,3],[26,17,16,130.15,3],[18,17,16,123.85,3],[19,18,17,113.82,3],[20,19,18,104.09,3],[26,20,21,116.75,3],[26,20,19,111.19,3],[21,20,19,132.05,3],[23,21,22,119.36,3],[23,21,20,118.02,3],[22,21,20,122.61,3],[24,23,21,118.91,3],[25,24,23,128.51,3],[26,25,24,112.25,3],[25,26,20,125.56,3],[25,26,17,129.55,3],[20,26,17,104.9,3]],"t":[[7,6,5,1,47.8,30,3],[14,16,11,10,4.9,30,1],[17,16,11,10,-120.3,30,1],[16,14,12,10,33.9,30,1],[14,12,10,11,-32.4,30,1],[12,14,16,11,-25.1,30,1],[18,17,16,11,-136.1,30,2],[26,17,16,11,42.9,30,2],[16,11,10,12,17.7,30,1],[17,16,14,12,97.1,30,1],[18,17,16,14,103.3,30,2],[26,17,16,14,-77.7,30,2],[16,11,10,9,138.6,30,1],[14,12,10,9,-151.8,30,1],[15,14,12,10,-82.4,30,1],[13,12,10,11,-156,30,1],[15,14,16,11,89.6,30,1],[16,14,12,13,153.1,30,1],[17,16,14,15,-148.3,30,1],[11,10,9,7,47.5,30,3],[12,10,9,7,164.4,30,3],[13,12,10,9,84.6,30,1],[15,14,12,13,36.7,30,1],[10,9,7,6,-172.7,30,3],[10,9,7,8,82.5,30,3],[3,2,1,0,-21.4,30,2],[4,2,1,0,161.1,30,2],[6,5,1,0,173,30,3],[6,5,1,2,47.6,30,3],[5,1,2,3,104.2,30,3],[5,1,2,4,-73.3,30,3],[8,7,6,5,-157.8,30,3],[9,7,6,5,97.2,30,3]],"c":[[1,0,2,5,2.452],[7,9,8,6,-5.503],[10,11,12,9,-2.554],[12,13,10,14,2.507],[14,15,12,16,2.756],[16,11,17,14,-2.298]],"p":[[[16,17,18,19,20,21,22,23,24,25,26],0.02],[[1,2,3,4],0.02]]},"SAH":{"g":"L-peptide","a":["N","CA","CB","CG","SD","C","O","OXT","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'","N9","C8","N7","C5","C6","N6","N1","C2","N3","C4"],"e":["N","C","C","C","S","C","O","O","C","C","O","C","O","C","O","C","N","C","N","C","C","N","N","C","N","C"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[1,5,1.525,0.021],[2,3,1.522,0.02],[3,4,1.819,0.02],[4,8,1.809,0.02],[5,6,1.231,0.02],[5,7,1.246,0.02],[8,9,1.523,0.02],[9,10,1.435,0.02],[9,11,1.525,0.02],[10,15,1.402,0.02],[11,12,1.406,0.02],[11,13,1.524,0.02],[13,14,1.393,0.02],[13,15,1.532,0.02],[15,16,1.44,0.02],[16,17,1.37,0.02],[16,25,1.366,0.02],[17,18,1.299,0.02],[18,19,1.372,0.02],[19,20,1.407,0.02],[19,25,1.386,0.02],[20,21,1.334,0.02],[20,22,1.338,0.02],[22,23,1.33,0.02],[23,24,1.322,0.02],[24,25,1.33,0.02]],"n":[[5,1,2,110.1,1.9],[5,1,0,111,2.8],[2,1,0,110.5,1.7],[3,2,1,111.91,3],[4,3,2,109.32,3],[8,4,3,101.77,3],[7,5,6,126.79,3],[7,5,1,116.32,3],[6,5,1,120.8,1.7],[9,8,4,113.58,3],[11,9,10,105.93,3],[11,9,8,114.35,3],[10,9,8,108.78,3],[15,10,9,110.39,3],[13,11,12,111.59,3],[13,11,9,101.25,3],[12,11,9,108.06,3],[15,13,14,114.27,3],[15,13,11,100.73,3],[14,13,11,111.66,3],[16,15,13,114.17,3],[16,15,10,109.49,3],[13,15,10,105.57,3],[25,16,17,106.17,3],[25,16,15,126.49,3],[17,16,15,127.33,3],[18,17,16,113.43,3],[19,18,17,104.4,3],[25,19,20,116.24,3],[25,19,18,110.81,3],[20,19,18,132.94,3],[22,20,21,119.23,3],[22,20,19,117.92,3],[21,20,19,122.86,3],[23,22,20,119.17,3],[24,23,22,128.45,3],[25,24,23,111.67,3],[24,25,19,126.55,3],[24,25,16,128.26,3],[19,25,16,105.19,3]],"t":[[9,8,4,3,-68.6,30,3],[4,3,2,1,-176.6,30,3]],"c":[[1,0,2,5,-2.51],[9,10,8,11,2.534],[11,12,9,13,2.706],[13,14,11,15,2.527],[15,10,16,13,-2.347]],"p":[[[15,16,17,18,19,20,21,22,23,24,25],0.02],[[1,5,6,7],0.02]]},"PLP":{"g":"ligand","a":["N1","C2","C2A","C3","O3","C4","C4A","O4A","C5","C6","C5A","O4P","P","O1P","O2P","O3P"],"e":["N","C","C","C","O","C","C","O","C","C","C","O","P","O","O","O"],"b":[[0,1,1.325,0.02],[0,9,1.344,0.02],[1,2,1.497,0.02],[1,3,1.412,0.02],[3,4,1.342,0.02],[3,5,1.402,0.02],[5,6,1.462,0.02],[5,8,1.41,0.02],[6,7,1.234,0.02],[8,9,1.38,0.02],[8,10,1.506,0.02],[10,11,1.42,0.02],[11,12,1.687,0.02],[12,13,1.526,0.02],[12,14,1.519,0.02],[12,15,1.523,0.02]],"n":[[9,0,1,120.06,3],[3,1,2,119.98,3],[3,1,0,120.56,3],[2,1,0,119.46,3],[5,3,4,122.2,3],[5,3,1,119.64,3],[4,3,1,118.16,3],[8,5,6,121.4,3],[8,5,3,118.55,3],[6,5,3,120.05,3],[7,6,5,122.39,3],[10,8,9,120.56,3],[10,8,5,121.98,3],[9,8,5,117.45,3],[8,9,0,123.75,3],[11,10,8,109.53,3],[12,11,10,118.33,3],[15,12,14,114.87,3],[15,12,13,113.41,3],[14,12,13,114.55,3],[15,12,11,105.73,3],[14,12,11,101.47,3],[13,12,11,105.06,3]],"t":[[7,6,5,3,-0.6,30,2],[11,10,8,5,67.4,30,2],[8,5,6,7,179.6,30,2],[11,10,8,9,-111.4,30,2],[12,11,10,8,-146.2,30,3],[13,12,11,10,65.6,30,3],[14,12,11,10,-174.8,30,3],[15,12,11,10,-54.6,30,3]],"c":[],"p":[[[0,1,2,3,4,5,6,8,9,10],0.02]]},"COA":{"g":"ligand","a":["N1A","C2A","N3A","C4A","C5A","C6A","N6A","N7A","C8A","N9A","C1B","C2B","O2B","C3B","O3B","P3B","O7A","O8A","O9A","C4B","O4B","C5B","O5B","P1A","O1A","O2A","O3A","P2A","O4A","O5A","O6A","CBP","CCP","CDP","CEP","CAP","OAP","C9P","O9P","N8P","C7P","C6P","C5P","O5P","N4P","C3P","C2P","S1P"],"e":["N","C","N","C","C","C","N","N","C","N","C","C","O","C","O","P","O","O","O","C","O","C","O","P","O","O","O","P","O","O","O","C","C","C","C","C","O","C","O","N","C","C","C","O","N","C","C","S"],"b":[[0,1,1.338,0.02],[0,5,1.346,0.02],[1,2,1.33,0.02],[2,3,1.338,0.02],[3,4,1.395,0.02],[3,9,1.381,0.02],[4,5,1.408,0.02],[4,7,1.385,0.02],[5,6,1.343,0.02],[7,8,1.309,0.02],[8,9,1.377,0.02],[9,10,1.446,0.02],[10,11,1.533,0.02],[10,20,1.418,0.02],[11,12,1.399,0.02],[11,13,1.538,0.02],[13,14,1.419,0.02],[13,19,1.529,0.02],[14,15,1.683,0.02],[15,16,1.541,0.02],[15,17,1.514,0.02],[15,18,1.518,0.02],[19,20,1.453,0.02],[19,21,1.521,0.02],[21,22,1.43,0.02],[22,23,1.626,0.02],[23,24,1.491,0.02],[23,25,1.494,0.02],[23,26,1.631,0.02],[26,27,1.632,0.02],[27,28,1.495,0.02],[27,29,1.491,0.02],[27,30,1.62,0.02],[30,32,1.431,0.02],[31,32,1.535,0.02],[31,33,1.535,0.02],[31,34,1.533,0.02],[31,35,1.555,0.02],[35,36,1.427,0.02],[35,37,1.536,0.02],[37,38,1.232,0.02],[37,39,1.34,0.02],[39,40,1.449,0.02],[40,41,1.535,0.02],[41,42,1.514,0.02],[42,43,1.233,0.02],[42,44,1.348,0.02],[44,45,1.451,0.02],[45,46,1.527,0.02],[46,47,1.835,0.02]],"n":[[5,0,1,118.83,3],[2,1,0,128.34,3],[3,2,1,112.26,3],[9,3,4,105.15,3],[9,3,2,129.27,3],[4,3,2,125.58,3],[7,4,5,132.31,3],[7,4,3,110.79,3],[5,4,3,116.87,3],[6,5,4,122.68,3],[6,5,0,119.19,3],[4,5,0,118.11,3],[8,7,4,104.33,3],[9,8,7,113.61,3],[10,9,8,124.69,3],[10,9,3,129.16,3],[8,9,3,106.12,3],[20,10,11,105.6,3],[20,10,9,109.51,3],[11,10,9,115.22,3],[13,11,12,117.81,3],[13,11,10,100.34,3],[12,11,10,113.08,3],[19,13,14,108.57,3],[19,13,11,101.71,3],[14,13,11,112.07,3],[15,14,13,119.83,3],[18,15,17,115.92,3],[18,15,16,113.04,3],[17,15,16,113.78,3],[18,15,14,106.33,3],[17,15,14,102.33,3],[16,15,14,103.69,3],[21,19,20,107.71,3],[21,19,13,115.17,3],[20,19,13,106.46,3],[19,20,10,109.26,3],[22,21,19,111.24,3],[23,22,21,120.98,3],[26,23,25,105,3],[26,23,24,110.5,3],[25,23,24,120.41,3],[26,23,22,103.29,3],[25,23,22,110.65,3],[24,23,22,105.76,3],[27,26,23,135.11,3],[30,27,29,105.76,3],[30,27,28,110.27,3],[29,27,28,120.51,3],[30,27,26,101.23,3],[29,27,26,111.67,3],[28,27,26,105.77,3],[32,30,27,120.92,3],[35,31,34,110.81,3],[35,31,33,108.84,3],[34,31,33,109.99,3],[35,31,32,108.01,3],[34,31,32,110.49,3],[33,31,32,108.64,3],[31,32,30,109.33,3],[37,35,36,111.19,3],[37,35,31,112.48,3],[36,35,31,108.26,3],[39,37,38,124.01,3],[39,37,35,114.91,3],[38,37,35,121.07,3],[40,39,37,124.52,3],[41,40,39,113.02,3],[42,41,40,111.56,3],[44,42,43,122.6,3],[44,42,41,115.78,3],[43,42,41,121.59,3],[45,44,42,122.98,3],[46,45,44,111.37,3],[47,46,45,108.9,3]],"t":[[11,10,9,3,-52.1,30,2],[20,10,9,3,66.8,30,2],[11,10,9,8,130.2,30,2],[20,10,9,8,-110.9,30,2],[13,11,10,9,159.2,30,1],[19,20,10,9,-147.3,30,1],[19,13,11,10,-38.3,30,1],[13,19,20,10,-2.8,30,1],[19,20,10,11,-22.6,30,1],[20,19,13,11,26.5,30,1],[20,10,11,13,38.3,30,1],[12,11,10,9,-74.4,30,1],[14,13,11,10,77.5,30,1],[21,19,20,10,121.3,30,1],[21,19,13,11,-92.7,30,1],[20,10,11,12,164.7,30,1],[19,13,11,12,-161.4,30,1],[20,19,13,14,-91.8,30,1],[15,14,13,11,93.3,30,3],[14,13,11,12,-45.7,30,1],[22,21,19,13,-66.7,30,3],[21,19,13,14,148.9,30,1],[19,13,14,15,-155.1,30,2],[22,21,19,20,174.7,30,3],[16,15,14,13,-67.6,30,3],[17,15,14,13,173.8,30,3],[18,15,14,13,51.8,30,3],[23,22,21,19,-87.5,30,3],[24,23,22,21,176.9,30,3],[25,23,22,21,44.9,30,3],[26,23,22,21,-67,30,3],[27,26,23,22,-49.8,30,3],[28,27,26,23,-147.2,30,3],[29,27,26,23,-14.4,30,3],[30,27,26,23,97.8,30,3],[27,26,23,24,63,30,3],[27,26,23,25,-165.8,30,3],[32,30,27,26,59.7,30,3],[31,32,30,27,157.5,30,3],[32,30,27,28,-51.9,30,3],[32,30,27,29,176.3,30,3],[33,31,32,30,-68.5,30,2],[34,31,32,30,52.3,30,2],[35,31,32,30,173.6,30,2],[38,37,35,31,79.6,30,3],[39,37,35,31,-99.4,30,3],[36,35,31,32,168.6,30,3],[37,35,31,32,-68.2,30,3],[36,35,31,33,50.8,30,3],[37,35,31,33,174,30,3],[36,35,31,34,-70.3,30,3],[37,35,31,34,53,30,3],[38,37,35,36,-158.8,30,3],[39,37,35,36,22.2,30,3],[41,40,39,37,101.5,30,3],[42,41,40,39,-68.8,30,3],[43,42,41,40,-80.1,30,3],[44,42,41,40,97.9,30,3],[46,45,44,42,-86.1,30,3],[47,46,45,44,178.8,30,3]],"c":[[10,9,11,20,-2.348],[11,12,13,10,2.403],[13,14,19,11,2.727],[19,20,13,21,-2.558],[35,31,36,37,-2.501]],"p":[[[0,1,2,3,4,5,6,7,8,9,10],0.02],[[41,42,43,44,45],0.02],[[35,37,38,39,40],0.02]]},"CMO":{"g":"ligand","a":["C","O"],"e":["C","O"],"b":[[0,1,1.141,0.02]],"n":[],"t":[],"c":[],"p":[]},"FES":{"g":"ligand","a":["FE1","FE2","S1","S2"],"e":["FE","FE","S","S"],"b":[[0,2,2.204,0.024],[0,3,2.204,0.024],[1,2,2.204,0.024],[1,3,2.204,0.024]],"n":[[3,0,2,104.33,1.2],[3,1,2,104.33,1.14],[1,2,0,75.66,1.2],[1,3,0,75.66,1.14]],"t":[[2,0,3,1,0,30,1],[0,3,1,2,0,30,1],[3,1,2,0,0,30,1],[1,2,0,3,0,30,1]],"c":[],"p":[]},"SF4":{"g":"Ion/Group/Compound","a":["FE1","FE2","FE3","FE4","S1","S2","S3","S4"],"e":["FE","FE","FE","FE","S","S","S","S"],"b":[[0,5,2.28,0.03],[0,6,2.28,0.03],[0,7,2.28,0.03],[1,4,2.28,0.03],[1,6,2.28,0.03],[1,7,2.28,0.03],[2,4,2.28,0.03],[2,5,2.28,0.03],[2,7,2.28,0.03],[3,4,2.28,0.03],[3,5,2.28,0.03],[3,6,2.28,0.03]],"n":[[7,0,6,104.1,1.5],[7,0,5,104.1,1.5],[6,0,5,104.1,1.5],[7,1,6,104.1,1.5],[7,1,4,104.1,1.5],[6,1,4,104.1,1.5],[7,2,5,104.1,1.5],[7,2,4,104.1,1.5],[5,2,4,104.1,1.5],[6,3,5,104.1,1.5],[6,3,4,104.1,1.5],[5,3,4,104.1,1.5],[3,4,2,73.7,1.5],[3,4,1,73.7,1.5],[2,4,1,73.7,1.5],[3,5,2,73.7,1.5],[3,5,0,73.7,1.5],[2,5,0,73.7,1.5],[3,6,1,73.7,1.5],[3,6,0,73.7,1.5],[1,6,0,73.7,1.5],[2,7,1,73.7,1.5],[2,7,0,73.7,1.5],[1,7,0,73.7,1.5]],"t":[],"c":[[0,5,6,7,-10.555],[1,6,7,4,10.555],[2,7,4,5,-10.555],[3,4,5,6,10.555]],"p":[]},"ACE":{"g":"ligand","a":["C","O","CH3"],"e":["C","O","C"],"b":[[0,1,1.199,0.02],[0,2,1.506,0.02]],"n":[[2,0,1,123.82,3]],"t":[],"c":[],"p":[]},"NH2":{"g":"ligand","a":["N"],"e":["N"],"b":[],"n":[],"t":[],"c":[],"p":[]},"PCA":{"g":"L-peptide","a":["N","CA","CB","CG","CD","OE","C","O","OXT"],"e":["N","C","C","C","C","O","C","O","O"],"b":[[0,1,1.458,0.019],[0,4,1.345,0.02],[1,2,1.53,0.02],[1,6,1.525,0.021],[2,3,1.525,0.02],[3,4,1.517,0.02],[4,5,1.221,0.02],[6,7,1.231,0.02],[6,8,1.247,0.02]],"n":[[4,0,1,114.17,3],[6,1,2,110.1,1.9],[6,1,0,111,2.8],[2,1,0,110.5,1.7],[3,2,1,103.25,3],[4,3,2,103.97,3],[5,4,3,126.48,3],[5,4,0,126.29,3],[3,4,0,107.23,3],[8,6,7,127.86,3],[8,6,1,114.54,3],[7,6,1,120.8,1.7]],"t":[[2,3,4,0,11.4,30,1],[4,3,2,1,-26.4,30,1]],"c":[[1,0,2,6,-2.51]],"p":[[[0,1,3,4,5],0.02],[[1,6,7,8],0.02]]},"SEP":{"g":"L-peptide","a":["N","CA","CB","OG","P","O1P","O2P","O3P","C","O"],"e":["N","C","C","O","P","O","O","O","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[2,3,1.417,0.02],[3,4,1.61,0.02],[5,4,1.61,0.02],[6,4,1.61,0.02],[7,4,1.61,0.02],[1,8,1.525,0.021],[8,9,1.231,0.02]],"n":[[2,1,8,110.1,1.9],[0,1,2,110.5,1.7],[1,2,3,111.1,2],[2,3,4,110,3],[3,4,5,109,3],[3,4,6,109,3],[3,4,7,109,3],[5,4,6,109,3],[5,4,7,109,3],[6,4,7,109,3],[0,1,8,111.2,2.8],[1,8,9,120.8,1.7]],"t":[[0,1,2,3,180,15,3],[1,2,3,4,180,30,2],[2,3,4,7,180,30,3]],"c":[[1,0,2,8,-2.503]],"p":[]},"TPO":{"g":"L-peptide","a":["N","CA","CB","CG2","OG1","P","O1P","O2P","O3P","C","O","OXT"],"e":["N","C","C","C","O","P","O","O","O","C","O","O"],"b":[[0,1,1.458,0.019],[1,2,1.54,0.027],[1,9,1.525,0.021],[2,3,1.525,0.02],[2,4,1.406,0.02],[4,5,1.717,0.02],[5,6,1.525,0.02],[5,7,1.528,0.02],[5,8,1.528,0.02],[9,10,1.231,0.02],[9,11,1.25,0.02]],"n":[[9,1,2,109.1,2.2],[9,1,0,111,2.8],[2,1,0,111.5,1.7],[4,2,3,110.11,3],[4,2,1,108.75,3],[3,2,1,111.39,3],[5,4,2,119.31,3],[8,5,7,113.68,3],[8,5,6,115.11,3],[7,5,6,114.94,3],[8,5,4,105.46,3],[7,5,4,105.22,3],[6,5,4,100.43,3],[11,9,10,126.37,3],[11,9,1,116.72,3],[10,9,1,120.8,1.7]],"t":[[6,5,4,2,173.7,30,3]],"c":[[1,0,2,9,-2.526],[2,4,1,3,-2.482]],"p":[[[1,9,10,11],0.02]]},"PTR":{"g":"L-peptide","a":["N","CA","C","O","OXT","CB","CG","CD1","CD2","CE1","CE2","CZ","OH","P","O1P","O2P","O3P"],"e":["N","C","C","O","O","C","C","C","C","C","C","C","O","P","O","O","O"],"b":[[0,1,1.458,0.019],[1,2,1.525,0.021],[1,5,1.53,0.02],[2,3,1.231,0.02],[2,4,1.246,0.02],[5,6,1.502,0.02],[6,7,1.393,0.02],[6,8,1.394,0.02],[7,9,1.389,0.02],[8,10,1.386,0.02],[9,11,1.398,0.02],[10,11,1.4,0.02],[11,12,1.339,0.02],[12,13,1.769,0.02],[13,14,1.522,0.02],[13,15,1.518,0.02],[13,16,1.52,0.02]],"n":[[0,1,2,111.7,3],[0,1,5,113.99,3],[2,1,5,110.01,3],[1,2,3,115.53,3],[1,2,4,117.63,3],[3,2,4,126.83,3],[1,5,6,114.68,3],[5,6,7,121.85,3],[5,6,8,121.09,3],[7,6,8,117.06,3],[6,7,9,121.6,3],[6,8,10,121.92,3],[7,9,11,121.02,3],[8,10,11,120.79,3],[9,11,10,117.56,3],[9,11,12,120.4,3],[10,11,12,122.03,3],[11,12,13,118.65,3],[12,13,14,104.35,3],[12,13,15,99.92,3],[12,13,16,102.8,3],[14,13,15,115.39,3],[14,13,16,115.01,3],[15,13,16,116.26,3]],"t":[[1,5,6,7,-90.5,30,2],[8,6,5,1,89.4,30,2],[13,12,11,9,-110.5,30,2],[13,12,11,10,70.5,30,2],[11,12,13,14,-65.8,30,3],[6,5,1,0,63.2,30,3],[6,5,1,2,-63.2,30,3],[15,13,12,11,174.6,30,2],[16,13,12,11,54.6,30,2],[3,2,1,0,166.9,30,2],[4,2,1,0,-14,30,2],[5,1,2,3,-65.5,30,3],[5,1,2,4,113.6,30,3]],"c":[[1,0,2,5,2.352]],"p":[[[5,6,7,8,9,10,11,12],0.02],[[1,2,3,4],0.02]]},"CSO":{"g":"L-peptide","a":["N","CA","CB","SG","C","O","OXT","OD"],"e":["N","C","C","S","C","O","O","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[1,4,1.525,0.021],[2,3,1.803,0.02],[3,7,1.668,0.02],[4,5,1.231,0.02],[4,6,1.246,0.02]],"n":[[4,1,2,110.1,1.9],[4,1,0,111,2.8],[2,1,0,110.5,1.7],[3,2,1,115.27,3],[7,3,2,101.76,3],[6,4,5,127.29,3],[6,4,1,116.87,3],[5,4,1,120.8,1.7]],"t":[],"c":[[1,0,2,4,-2.51]],"p":[[[1,4,5,6],0.02]]},"KCX":{"g":"L-peptide","a":["N","CA","CB","CG","CD","CE","NZ","C","O","CX","OXT","OQ1","OQ2"],"e":["N","C","C","C","C","C","N","C","O","C","O","O","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[1,7,1.525,0.021],[2,3,1.527,0.02],[3,4,1.527,0.02],[4,5,1.533,0.02],[5,6,1.442,0.02],[6,9,1.411,0.02],[7,8,1.231,0.02],[7,10,1.252,0.02],[9,11,1.25,0.02],[9,12,1.251,0.02]],"n":[[7,1,2,110.1,1.9],[7,1,0,111,2.8],[2,1,0,110.5,1.7],[3,2,1,114.2,3],[4,3,2,113.95,3],[5,4,3,114,3],[6,5,4,115.21,3],[9,6,5,121.36,3],[10,7,8,126.38,3],[10,7,1,116,3],[8,7,1,120.8,1.7],[12,9,11,127.1,3],[12,9,6,115.79,3],[11,9,6,117.07,3]],"t":[[4,3,2,1,168.2,30,3],[5,4,3,2,-61.5,30,3],[6,5,4,3,-50.9,30,3],[9,6,5,4,-70.5,30,3],[11,9,6,5,-22.6,30,2]],"c":[[1,0,2,7,-2.51]],"p":[[[1,7,8,10],0.02],[[6,9,11,12],0.02]]},"LLP":{"g":"L-peptide","a":["N1","C2","C2'","C3","O3","C4","C4'","C5","C6","C5'","OP4","P","OP1","OP2","OP3","N","CA","CB","CG","CD","CE","NZ","C","O","OXT"],"e":["N","C","C","C","O","C","C","C","C","C","O","P","O","O","O","N","C","C","C","C","C","N","C","O","O"],"b":[[0,1,1.319,0.02],[0,8,1.333,0.02],[1,2,1.498,0.02],[1,3,1.409,0.02],[3,4,1.33,0.02],[3,5,1.402,0.02],[5,6,1.464,0.02],[5,7,1.405,0.02],[6,21,1.273,0.02],[7,8,1.382,0.02],[7,9,1.508,0.02],[9,10,1.396,0.02],[10,11,1.726,0.02],[11,12,1.521,0.02],[11,13,1.532,0.02],[11,14,1.524,0.02],[15,16,1.458,0.019],[16,17,1.53,0.02],[16,22,1.525,0.021],[17,18,1.532,0.02],[18,19,1.525,0.02],[19,20,1.527,0.02],[20,21,1.443,0.02],[22,23,1.231,0.02],[22,24,1.248,0.02]],"n":[[8,0,1,119.76,3],[3,1,2,119.98,3],[3,1,0,121.06,3],[2,1,0,118.96,3],[5,3,4,122.5,3],[5,3,1,119.25,3],[4,3,1,118.26,3],[7,5,6,121.51,3],[7,5,3,118.58,3],[6,5,3,119.92,3],[21,6,5,120.09,3],[9,7,8,120.42,3],[9,7,5,122.31,3],[8,7,5,117.27,3],[7,8,0,124.08,3],[10,9,7,110.44,3],[11,10,9,117.41,3],[14,11,13,113.69,3],[14,11,12,115.89,3],[13,11,12,115.14,3],[14,11,10,104.99,3],[13,11,10,104.33,3],[12,11,10,100.47,3],[22,16,17,110.1,1.9],[22,16,15,111,2.8],[17,16,15,110.5,1.7],[18,17,16,115.4,3],[19,18,17,114.85,3],[20,19,18,113.93,3],[21,20,19,111.05,3],[20,21,6,119.26,3],[24,22,23,126.39,3],[24,22,16,118.25,3],[23,22,16,120.8,1.7]],"t":[[21,6,5,3,2.1,30,2],[10,9,7,5,60.3,30,2],[19,20,21,6,-110.3,30,1],[12,11,10,9,177.8,30,3],[19,18,17,16,86.4,30,3],[20,19,18,17,-178.9,30,3],[21,20,19,18,-58.2,30,3]],"c":[[16,15,17,22,-2.51]],"p":[[[0,1,2,3,4,5,6,7,8,9],0.02],[[16,22,23,24],0.02],[[5,6,20,21],0.02]]},"HYP":{"g":"L-peptide","a":["N","CA","C","O","CB","CG","CD","OD1","OXT"],"e":["N","C","C","O","C","C","C","O","O"],"b":[[0,1,1.466,0.015],[0,6,1.473,0.014],[1,2,1.525,0.021],[1,4,1.53,0.02],[2,3,1.231,0.02],[2,8,1.25,0.02],[4,5,1.527,0.02],[5,6,1.53,0.02],[5,7,1.415,0.02]],"n":[[6,0,1,106.62,3],[4,1,2,110.1,1.9],[4,1,0,103,1.1],[2,1,0,112.1,2.5],[8,2,3,126.94,3],[8,2,1,114.27,3],[3,2,1,119,3],[5,4,1,104.85,3],[7,5,6,112.87,3],[7,5,4,113.51,3],[6,5,4,100.91,3],[5,6,0,103.2,1.5]],"t":[[5,6,0,1,34.5,30,1]],"c":[[1,0,2,4,2.718],[5,7,4,6,2.551]],"p":[[[1,2,3,8],0.02]]},"MLY":{"g":"L-peptide","a":["N","CA","CB","CG","CD","CE","NZ","CH1","CH2","C","O","OXT"],"e":["N","C","C","C","C","C","N","C","C","C","O","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[1,9,1.525,0.021],[2,3,1.527,0.02],[3,4,1.526,0.02],[4,5,1.522,0.02],[5,6,1.453,0.02],[6,7,1.446,0.02],[6,8,1.447,0.02],[9,10,1.231,0.02],[9,11,1.247,0.02]],"n":[[9,1,2,110.1,1.9],[9,1,0,111,2.8],[2,1,0,110.5,1.7],[3,2,1,114.31,3],[4,3,2,113.74,3],[5,4,3,111.88,3],[6,5,4,114.04,3],[8,6,7,110.36,3],[8,6,5,112.56,3],[7,6,5,110.79,3],[11,9,10,126.47,3],[11,9,1,116.21,3],[10,9,1,120.8,1.7]],"t":[[4,3,2,1,-61.4,30,3],[5,4,3,2,-173.7,30,3],[6,5,4,3,-173.1,30,3],[7,6,5,4,170.5,30,3]],"c":[[1,0,2,9,-2.51]],"p":[[[1,9,10,11],0.02]]},"CME":{"g":"L-peptide","a":["N","CA","CB","SG","SD","CE","CZ","OH","C","O","OXT"],"e":["N","C","C","S","S","C","C","O","C","O","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[1,8,1.525,0.021],[2,3,1.836,0.02],[3,4,2.053,0.02],[4,5,1.823,0.02],[5,6,1.509,0.02],[6,7,1.406,0.02],[8,9,1.231,0.02],[8,10,1.244,0.02]],"n":[[8,1,2,110.1,1.9],[8,1,0,111,2.8],[2,1,0,110.5,1.7],[3,2,1,110.77,3],[4,3,2,102.7,3],[5,4,3,103.23,3],[6,5,4,115.12,3],[7,6,5,109.9,3],[10,8,9,127.48,3],[10,8,1,116.28,3],[9,8,1,120.8,1.7]],"t":[[6,5,4,3,-60.1,30,3],[7,6,5,4,-58.2,30,3]],"c":[[1,0,2,8,-2.51]],"p":[[[1,8,9,10],0.02]]},"CSD":{"g":"L-peptide","a":["N","CA","CB","SG","C","O","OXT","OD1","OD2"],"e":["N","C","C","S","C","O","O","O","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[1,4,1.525,0.021],[2,3,1.816,0.02],[3,7,1.489,0.02],[3,8,1.645,0.02],[4,5,1.231,0.02],[4,6,1.248,0.02]],"n":[[4,1,2,110.1,1.9],[4,1,0,111,2.8],[2,1,0,110.5,1.7],[3,2,1,113.05,3],[8,3,7,109.1,3],[8,3,2,98.5,3],[7,3,2,104.4,3],[6,4,5,127.55,3],[6,4,1,115.37,3],[5,4,1,120.8,1.7]],"t":[[7,3,2,1,-172.1,30,3]],"c":[[1,0,2,4,-2.51]],"p":[[[1,4,5,6],0.02]]},"CSS":{"g":"L-peptide","a":["N","CA","CB","SG","SD","C","O","OXT"],"e":["N","C","C","S","S","C","O","O"],"b":[[0,1,1.458,0.019],[1,2,1.53,0.02],[1,5,1.525,0.021],[2,3,1.823,0.02],[3,4,2.061,0.02],[5,6,1.231,0.02],[5,7,1.245,0.02]],"n":[[5,1,2,110.1,1.9],[5,1,0,111,2.8],[2,1,0,110.5,1.7],[3,2,1,114.37,3],[4,3,2,102.61,3],[7,5,6,127.48,3],[7,5,1,116.81,3],[6,5,1,120.8,1.7]],"t":[],"c":[[1,0,2,5,-2.51]],"p":[[[1,5,6,7],0.02]]},"NLE":{"g":"L-peptide","a":["N","CA","C","O","OXT","CB","CG","CD","CE"],"e":["N","C","C","O","O","C","C","C","C"],"b":[[0,1,1.458,0.019],[1,2,1.525,0.021],[1,5,1.53,0.02],[2,3,1.231,0.02],[2,4,1.248,0.02],[5,6,1.523,0.02],[6,7,1.524,0.02],[7,8,1.523,0.02]],"n":[[5,1,2,110.1,1.9],[5,1,0,110.5,1.7],[2,1,0,111,2.8],[4,2,3,126.77,3],[4,2,1,117.01,3],[3,2,1,120.8,1.7],[6,5,1,114.27,3],[7,6,5,113.06,3],[8,7,6,112.95,3]],"t":[[7,6,5,1,179.9,30,3],[8,7,6,5,179.1,30,3]],"c":[[1,0,2,5,2.51]],"p":[[[1,2,3,4],0.02]]},"ABA":{"g":"L-peptide","a":["N","CA","C","O","CB","CG","OXT"],"e":["N","C","C","O","C","C","O"],"b":[[0,1,1.458,0.019],[1,2,1.525,0.021],[1,4,1.521,0.033],[2,3,1.231,0.02],[2,6,1.25,0.02],[4,5,1.525,0.02]],"n":[[4,1,2,110.5,1.5],[4,1,0,110.4,1.5],[2,1,0,111,2.8],[6,2,3,126.55,3],[6,2,1,114.8,3],[3,2,1,120.8,1.7],[5,4,1,113.64,3]],"t":[],"c":[[1,0,2,4,2.485]],"p":[[[1,2,3,6],0.02]]},"DAL":{"g":"D-peptide","a":["N","CA","CB","C","O","OXT"],"e":["N","C","C","C","O","O"],"b":[[0,1,1.458,0.019],[1,2,1.521,0.033],[1,3,1.525,0.021],[3,4,1.231,0.02],[3,5,1.247,0.02]],"n":[[3,1,2,110.5,1.5],[3,1,0,111,2.8],[2,1,0,110.4,1.5],[5,3,4,126.3,3],[5,3,1,120.8,1.7],[4,3,1,120.8,1.7]],"t":[[4,3,1,0,-19.8,30,2],[5,3,1,0,162.5,30,2],[4,3,1,2,-142.9,30,2],[5,3,1,2,39.4,30,2]],"c":[[1,0,2,3,2.485]],"p":[[[1,3,4,5],0.02]]},"MLE":{"g":"L-peptide","a":["N","CN","CA","CB","CG","CD1","CD2","C","O","OXT"],"e":["N","C","C","C","C","C","C","C","O","O"],"b":[[0,1,1.451,0.02],[0,2,1.458,0.019],[2,3,1.53,0.02],[2,7,1.525,0.021],[3,4,1.53,0.02],[4,5,1.526,0.02],[4,6,1.525,0.02],[7,8,1.231,0.02],[7,9,1.248,0.02]],"n":[[2,0,1,114.52,3],[7,2,3,110.1,1.9],[7,2,0,111,2.8],[3,2,0,110.5,1.7],[4,3,2,115.48,3],[6,4,5,110.41,3],[6,4,3,112.08,3],[5,4,3,110.05,3],[9,7,8,126.37,3],[9,7,2,116.63,3],[8,7,2,120.8,1.7]],"t":[[5,4,3,2,177,30,3]],"c":[[2,0,3,7,-2.51]],"p":[[[2,7,8,9],0.02]]},"AIB":{"g":"L-peptide","a":["N","CA","C","O","OXT","CB1","CB2"],"e":["N","C","C","O","O","C","C"],"b":[[0,1,1.458,0.019],[1,2,1.525,0.021],[1,5,1.538,0.02],[1,6,1.526,0.02],[2,3,1.231,0.02],[2,4,1.248,0.02]],"n":[[6,1,5,109.19,3],[6,1,2,111.6,3],[5,1,2,106.76,3],[6,1,0,108.11,3],[5,1,0,111.95,3],[2,1,0,111,2.8],[4,2,3,126.42,3],[4,2,1,116.7,3],[3,2,1,120.8,1.7]],"t":[[3,2,1,0,154.2,30,3]],"c":[],"p":[[[1,2,3,4],0.02]]}};
/* Additives, cofactors and ions beyond the core set, converted like the core set from GeoStd (Phenix; BSD licence,
 * Copyright (c) 2009 The Regents of the University of California / LBNL): nucleotides, glutathione, detergents, PEGs,
 * sugars, fatty acids, buffers. Hemes (HEM/HEC/HEA/HEB) and GDP/GTP are not in GeoStd: they are restrained to their
 * input geometry unless a dictionary is loaded. */
RF.LIB_EXTRA = {"BCT":{"g":"ligand","a":["C","O1","O2","O3"],"e":["C","O","O","O"],"b":[[0,1,1.236,0.02],[0,2,1.241,0.02],[0,3,1.389,0.02]],"n":[[3,0,2,116.24,3],[3,0,1,113.84,3],[2,0,1,129.92,3]],"t":[],"c":[],"p":[[[0,1,2,3],0.02]]},"AZI":{"g":"ligand","a":["N1","N2","N3"],"e":["N","N","N"],"b":[[0,1,1.168,0.02],[1,2,1.168,0.02]],"n":[[2,1,0,174.75,3]],"t":[],"c":[],"p":[]},"OXY":{"g":"ligand","a":["O1","O2"],"e":["O","O"],"b":[[0,1,1.109,0.02]],"n":[],"t":[],"c":[],"p":[]},"PER":{"g":"ligand","a":["O1","O2"],"e":["O","O"],"b":[[0,1,1.109,0.02]],"n":[],"t":[],"c":[],"p":[]},"CYN":{"g":"ligand","a":["C","N"],"e":["C","N"],"b":[[0,1,1.135,0.02]],"n":[],"t":[],"c":[],"p":[]},"CO3":{"g":"ligand","a":["C","O1","O2","O3"],"e":["C","O","O","O"],"b":[[0,1,1.285,0.02],[0,2,1.285,0.02],[0,3,1.286,0.02]],"n":[[3,0,2,120.08,3],[3,0,1,119.88,3],[2,0,1,120.04,3]],"t":[],"c":[],"p":[[[0,1,2,3],0.02]]},"NO2":{"g":"ligand","a":["N","O1","O2"],"e":["N","O","O"],"b":[[0,1,1.243,0.02],[0,2,1.243,0.02]],"n":[[2,0,1,115.92,3]],"t":[],"c":[],"p":[]},"SCN":{"g":"ligand","a":["S","C","N"],"e":["S","C","N"],"b":[[0,1,1.645,0.02],[1,2,1.169,0.02]],"n":[[2,1,0,180,3]],"t":[],"c":[],"p":[]},"GSH":{"g":"peptide","a":["N1","CA1","C1","O11","O12","CB1","CG1","CD1","OE1","N2","CA2","C2","O2","CB2","SG2","N3","CA3","C3","O31","O32"],"e":["N","C","C","O","O","C","C","C","O","N","C","C","O","C","S","N","C","C","O","O"],"b":[[0,1,1.471,0.02],[1,2,1.551,0.02],[1,5,1.532,0.02],[2,3,1.259,0.02],[2,4,1.256,0.02],[5,6,1.528,0.02],[6,7,1.514,0.02],[7,8,1.229,0.02],[7,9,1.356,0.02],[9,10,1.448,0.02],[10,11,1.54,0.02],[10,13,1.526,0.02],[11,12,1.232,0.02],[11,15,1.336,0.02],[13,14,1.835,0.02],[15,16,1.446,0.02],[16,17,1.552,0.02],[17,18,1.256,0.02],[17,19,1.25,0.02]],"n":[[5,1,2,110.95,3],[5,1,0,108.21,3],[2,1,0,111.41,3],[4,2,3,125.98,3],[4,2,1,117.99,3],[3,2,1,116.02,3],[6,5,1,113.6,3],[7,6,5,111.95,3],[9,7,8,121.97,3],[9,7,6,115.65,3],[8,7,6,122.37,3],[10,9,7,123.12,3],[13,10,11,109.11,3],[13,10,9,110.77,3],[11,10,9,114.61,3],[15,11,12,124.23,3],[15,11,10,116.58,3],[12,11,10,119.18,3],[14,13,10,109.61,3],[16,15,11,123.27,3],[17,16,15,115.37,3],[19,17,18,127.35,3],[19,17,16,118.48,3],[18,17,16,114.17,3]],"t":[[3,2,1,0,138.94,30,3],[4,2,1,0,-42.41,30,3],[6,5,1,0,-173.18,30,3],[7,6,5,1,173.15,30,3],[6,5,1,2,64.31,30,3],[5,1,2,3,-100.42,30,2],[5,1,2,4,78.22,30,2],[8,7,6,5,-49.61,30,3],[9,7,6,5,131.4,30,3],[11,10,9,7,-94.48,30,3],[13,10,9,7,141.55,30,3],[12,11,10,9,172.97,30,3],[15,11,10,9,-7.93,30,3],[14,13,10,9,-60.6,30,3],[14,13,10,11,172.33,30,3],[17,16,15,11,-84.67,30,3],[13,10,11,12,-62.18,30,2],[15,11,10,13,116.92,30,3],[18,17,16,15,-177.78,30,3],[19,17,16,15,2.25,30,3]],"c":[[1,0,2,5,2.6148640100871074],[10,9,11,13,2.398837427333081]],"p":[[[6,7,8,9,10],0.02],[[10,11,12,15,16],0.02],[[1,2,3,4],0.02],[[16,17,18,19],0.02]]},"GNP":{"g":"ligand","a":["PG","O1G","O2G","O3G","N3B","PB","O1B","O2B","O3A","PA","O1A","O2A","O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'","N9","C8","N7","C5","C6","O6","N1","C2","N2","N3","C4"],"e":["P","O","O","O","N","P","O","O","O","P","O","O","O","C","C","O","C","O","C","O","C","N","C","N","C","C","O","N","C","N","N","C"],"b":[[0,1,1.531,0.02],[0,2,1.528,0.02],[0,3,1.532,0.02],[0,4,1.801,0.02],[4,5,1.681,0.02],[5,6,1.507,0.02],[5,7,1.505,0.02],[5,8,1.687,0.02],[8,9,1.627,0.02],[9,10,1.496,0.02],[9,11,1.499,0.02],[9,12,1.66,0.02],[12,13,1.403,0.02],[13,14,1.514,0.02],[14,15,1.432,0.02],[14,16,1.529,0.02],[15,20,1.396,0.02],[16,17,1.408,0.02],[16,18,1.525,0.02],[18,19,1.397,0.02],[18,20,1.535,0.02],[20,21,1.444,0.02],[21,22,1.375,0.02],[21,31,1.361,0.02],[22,23,1.298,0.02],[23,24,1.372,0.02],[24,25,1.425,0.02],[24,31,1.382,0.02],[25,26,1.219,0.02],[25,27,1.403,0.02],[27,28,1.366,0.02],[28,29,1.343,0.02],[28,30,1.309,0.02],[30,31,1.341,0.02]],"n":[[4,0,3,106.35,3],[4,0,2,104.96,3],[3,0,2,113.82,3],[4,0,1,101.2,3],[3,0,1,114.34,3],[2,0,1,114.47,3],[5,4,0,123.35,3],[8,5,7,107.69,3],[8,5,6,103.02,3],[7,5,6,119.66,3],[8,5,4,100.48,3],[7,5,4,110.49,3],[6,5,4,113.2,3],[9,8,5,126.68,3],[12,9,11,108.8,3],[12,9,10,103.95,3],[11,9,10,121.48,3],[12,9,8,97.31,3],[11,9,8,111.25,3],[10,9,8,110.95,3],[13,12,9,120.88,3],[14,13,12,110.02,3],[16,14,15,106.06,3],[16,14,13,114.8,3],[15,14,13,110.65,3],[20,15,14,110.83,3],[18,16,17,111.37,3],[18,16,14,102.05,3],[17,16,14,107.88,3],[20,18,19,113.87,3],[20,18,16,101.04,3],[19,18,16,111.54,3],[21,20,18,113.66,3],[21,20,15,109.06,3],[18,20,15,106.11,3],[31,21,22,106.5,3],[31,21,20,126.37,3],[22,21,20,127.09,3],[23,22,21,112.76,3],[24,23,22,104.77,3],[31,24,25,118.7,3],[31,24,23,110.71,3],[25,24,23,130.59,3],[27,25,26,120.49,3],[27,25,24,110.56,3],[26,25,24,128.95,3],[28,27,25,126.14,3],[30,28,29,119.77,3],[30,28,27,122.96,3],[29,28,27,117.25,3],[31,30,28,113.25,3],[30,31,24,128.38,3],[30,31,21,126.35,3],[24,31,21,105.26,3]],"t":[[14,13,12,9,-172.04,30,3],[6,5,4,0,-87.57,30,3],[5,4,0,1,153.79,30,3],[10,9,8,5,-77.64,30,3],[18,20,15,14,-17.67,30,1],[21,20,15,14,-140.47,30,1],[20,18,16,14,-35.75,30,1],[18,16,14,15,26.92,30,1],[16,18,20,15,33.7,30,1],[22,21,20,15,47.37,30,2],[31,21,20,15,-135.53,30,2],[20,15,14,16,-6,30,1],[21,20,18,16,153.55,30,1],[22,21,20,18,-70.79,30,2],[31,21,20,18,106.32,30,2],[20,15,14,13,119.1,30,1],[18,16,14,13,-95.58,30,1],[19,18,16,14,-157.1,30,1],[17,16,14,15,-90.49,30,1],[19,18,20,15,153.39,30,1],[20,18,16,17,79.12,30,1],[21,20,18,19,-86.76,30,1],[15,14,13,12,-66.41,30,3],[16,14,13,12,53.57,30,3],[17,16,14,13,147.01,30,1],[19,18,16,17,-42.23,30,1],[9,8,5,4,-98.61,30,3],[9,8,5,6,144.39,30,3],[9,8,5,7,17.03,30,2],[13,12,9,8,-70.99,30,3],[13,12,9,10,175.22,30,3],[13,12,9,11,44.46,30,2]],"c":[[14,13,15,16,-2.4389440600312158],[16,17,14,18,2.7125813834922363],[18,19,16,20,2.549660958211297],[20,15,21,18,-2.3617895304988563]],"p":[[[20,21,22,23,24,25,26,27,28,29,30,31],0.02]]},"AMP":{"g":"non-polymer","a":["O3P","P","O1P","O2P","O5'","C5'","C4'","C3'","O3'","C2'","O2'","C1'","O4'","N9","C4","C5","N7","C8","N3","C2","N1","C6","N6"],"e":["O","P","O","O","O","C","C","C","O","C","O","C","O","N","C","C","N","C","N","C","N","C","N"],"b":[[2,1,1.51,0.02],[3,1,1.51,0.02],[1,0,1.51,0.02],[4,1,1.61,0.02],[5,4,1.426,0.02],[6,5,1.524,0.02],[6,12,1.426,0.02],[7,6,1.524,0.02],[12,11,1.426,0.02],[8,7,1.432,0.02],[9,7,1.524,0.02],[10,9,1.432,0.02],[11,9,1.524,0.02],[13,11,1.485,0.02],[13,17,1.337,0.02],[14,13,1.337,0.02],[17,16,1.35,0.02],[16,15,1.35,0.02],[15,21,1.49,0.02],[15,14,1.49,0.02],[22,21,1.355,0.02],[21,20,1.35,0.02],[20,19,1.337,0.02],[19,18,1.337,0.02],[18,14,1.355,0.02]],"n":[[0,1,2,119.9,3],[0,1,3,119.9,3],[0,1,4,108.2,3],[2,1,3,119.9,3],[2,1,4,108.2,3],[3,1,4,108.2,3],[1,4,5,120.5,3],[4,5,6,109.47,3],[5,6,7,111,3],[5,6,12,109.47,3],[7,6,12,109.47,3],[6,7,8,109.47,3],[6,7,9,111,3],[8,7,9,109.47,3],[7,9,10,109.47,3],[7,9,11,111,3],[10,9,11,109.47,3],[9,11,12,109.47,3],[9,11,13,109.47,3],[12,11,13,109.47,3],[11,12,6,111.8,3],[11,13,14,126,3],[11,13,17,126,3],[14,13,17,108,3],[13,14,15,108,3],[13,14,18,132,3],[15,14,18,120,3],[14,15,16,108,3],[14,15,21,120,3],[16,15,21,132,3],[15,16,17,108,3],[16,17,13,108,3],[14,18,19,120,3],[18,19,20,120,3],[19,20,21,120,3],[20,21,22,120,3],[20,21,15,120,3],[22,21,15,120,3]],"t":[[0,1,4,5,-59.998,20,1],[1,4,5,6,180,20,1],[4,5,6,7,176.887,20,3],[5,6,12,11,150,20,1],[5,6,7,9,-150,20,3],[6,7,9,11,0,20,3],[7,9,11,13,150,20,3],[9,11,12,6,-30,20,1],[9,11,13,14,91.554,20,1]],"c":[[6,5,12,7,-2.4999500938238333],[7,6,8,9,-2.510468817921269],[9,7,10,11,-2.510468817921269],[11,12,9,13,2.484440961021286]],"p":[[[13,11,17,14,16,15,21,20,19,18,22],0.02]]},"GMP":{"g":"ligand","a":["O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'","N9","C8","N7","C5","C6","O6","N1","C2","N2","N3","C4"],"e":["O","C","C","O","C","O","C","O","C","N","C","N","C","C","O","N","C","N","N","C"],"b":[[0,1,1.405,0.02],[1,2,1.516,0.02],[2,3,1.431,0.02],[2,4,1.53,0.02],[3,8,1.399,0.02],[4,5,1.403,0.02],[4,6,1.528,0.02],[6,7,1.39,0.02],[6,8,1.529,0.02],[8,9,1.442,0.02],[9,10,1.374,0.02],[9,19,1.36,0.02],[10,11,1.296,0.02],[11,12,1.371,0.02],[12,13,1.424,0.02],[12,19,1.383,0.02],[13,14,1.219,0.02],[13,15,1.401,0.02],[15,16,1.366,0.02],[16,17,1.34,0.02],[16,18,1.31,0.02],[18,19,1.339,0.02]],"n":[[2,1,0,108.57,3],[4,2,3,105.71,3],[4,2,1,112.6,3],[3,2,1,111.13,3],[8,3,2,110.72,3],[6,4,5,107.88,3],[6,4,2,100.6,3],[5,4,2,112.55,3],[8,6,7,109.71,3],[8,6,4,101.27,3],[7,6,4,116.86,3],[9,8,6,113.55,3],[9,8,3,109.19,3],[6,8,3,105.98,3],[19,9,10,106.44,3],[19,9,8,126.69,3],[10,9,8,126.87,3],[11,10,9,112.91,3],[12,11,10,104.7,3],[19,12,13,118.75,3],[19,12,11,110.72,3],[13,12,11,130.53,3],[15,13,14,120.6,3],[15,13,12,110.54,3],[14,13,12,128.86,3],[16,15,13,126.13,3],[18,16,17,119.99,3],[18,16,15,123.02,3],[17,16,15,116.97,3],[19,18,16,113.18,3],[18,19,12,128.37,3],[18,19,9,126.4,3],[12,19,9,105.23,3]],"t":[[6,8,3,2,-13.47,30,1],[9,8,3,2,-136.13,30,1],[8,6,4,2,-38.38,30,1],[6,4,2,3,31.86,30,1],[4,6,8,3,33.07,30,1],[10,9,8,3,50.54,30,2],[19,9,8,3,-130.09,30,2],[8,3,2,4,-11.97,30,1],[9,8,6,4,152.92,30,1],[10,9,8,6,-67.47,30,2],[19,9,8,6,111.9,30,2],[8,3,2,1,110.48,30,1],[6,4,2,1,-89.65,30,1],[7,6,4,2,-157.48,30,1],[5,4,2,3,-82.72,30,1],[7,6,8,3,157.18,30,1],[8,6,4,5,79.68,30,1],[9,8,6,7,-82.97,30,1],[3,2,1,0,57.14,30,3],[4,2,1,0,175.52,30,3],[5,4,2,1,155.77,30,1],[7,6,4,5,-39.43,30,1]],"c":[[2,1,3,4,-2.5147687429372994],[4,5,2,6,2.7077631238493196],[6,7,4,8,2.482499209051037],[8,3,9,6,-2.357630861862217]],"p":[[[8,9,10,11,12,13,14,15,16,17,18,19],0.02]]},"UMP":{"g":"ligand","a":["N1","C2","N3","C4","C5","C6","O2","O4","C1'","C2'","C3'","C4'","O3'","O4'","C5'","O5'","P","OP1","OP2","OP3"],"e":["N","C","N","C","C","C","O","O","C","C","C","C","O","O","C","O","P","O","O","O"],"b":[[0,1,1.431,0.02],[0,5,1.402,0.02],[0,8,1.508,0.02],[1,2,1.408,0.02],[1,6,1.225,0.02],[2,3,1.436,0.02],[3,4,1.443,0.02],[3,7,1.225,0.02],[4,5,1.357,0.02],[8,9,1.529,0.02],[8,13,1.435,0.02],[9,10,1.536,0.02],[10,11,1.553,0.02],[10,12,1.432,0.02],[11,13,1.46,0.02],[11,14,1.526,0.02],[14,15,1.469,0.02],[15,16,1.615,0.02],[16,17,1.671,0.02],[16,18,1.462,0.02],[16,19,1.667,0.02]],"n":[[8,0,5,121.16,3],[8,0,1,118.46,3],[5,0,1,120.38,3],[6,1,2,121.77,3],[6,1,0,121.48,3],[2,1,0,116.75,3],[3,2,1,124.11,3],[7,3,4,128.19,3],[7,3,2,116.8,3],[4,3,2,115.01,3],[5,4,3,122.01,3],[4,5,0,121.67,3],[13,8,9,108.04,3],[13,8,0,106.98,3],[9,8,0,112.37,3],[10,9,8,106.32,3],[12,10,11,108.13,3],[12,10,9,106.44,3],[11,10,9,105.47,3],[14,11,13,108.93,3],[14,11,10,115.94,3],[13,11,10,107.06,3],[11,13,8,111.8,3],[15,14,11,105.61,3],[16,15,14,117.38,3],[19,16,18,128.99,3],[19,16,17,54.51,3],[18,16,17,129.14,3],[19,16,15,104,3],[18,16,15,119.54,3],[17,16,15,103.15,3]],"t":[[10,9,8,0,106.77,30,1],[11,13,8,0,-114.67,30,1],[9,8,0,1,126.89,30,3],[13,8,0,1,-114.7,30,3],[9,8,0,5,-53.64,30,3],[13,8,0,5,64.77,30,3],[11,10,9,8,11.08,30,1],[10,11,13,8,0.66,30,1],[11,13,8,9,6.52,30,1],[13,11,10,9,-7.44,30,1],[13,8,9,10,-11.01,30,1],[12,10,9,8,125.82,30,1],[14,11,13,8,126.75,30,1],[14,11,10,9,-129.23,30,1],[13,11,10,12,-121,30,1],[15,14,11,10,35.05,30,3],[14,11,10,12,117.21,30,1],[15,14,11,13,-85.74,30,3],[16,15,14,11,-173.09,30,3],[17,16,15,14,-150.11,30,3],[18,16,15,14,1.22,30,3],[19,16,15,14,153.68,30,3]],"c":[[8,0,9,13,-2.573853271971644],[10,12,11,9,2.8680341521185384],[11,13,10,14,-2.5286111651135137]],"p":[[[0,1,2,3,4,5,6,7,8],0.02]]},"UDP":{"g":"RNA","a":["N1","C2","N3","C4","C5","C6","O2","O4","C1'","C2'","O2'","C3'","C4'","O4'","O3'","C5'","O5'","PA","O1A","O2A","O3A","PB","O1B","O2B","O3B"],"e":["N","C","N","C","C","C","O","O","C","C","O","C","C","O","O","C","O","P","O","O","O","P","O","O","O"],"b":[[0,1,1.379,0.02],[0,5,1.375,0.01],[0,8,1.471,0.016],[1,2,1.375,0.017],[1,6,1.223,0.011],[2,3,1.383,0.012],[3,4,1.433,0.018],[3,7,1.241,0.014],[4,5,1.343,0.016],[8,9,1.53,0.014],[8,13,1.415,0.014],[9,10,1.423,0.011],[9,11,1.53,0.013],[11,12,1.526,0.013],[11,14,1.423,0.014],[12,13,1.444,0.013],[12,15,1.508,0.011],[15,16,1.443,0.012],[16,17,1.581,0.015],[17,18,1.482,0.01],[17,19,1.527,0.018],[17,20,1.585,0.03],[20,21,1.584,0.01],[21,22,1.53,0.01],[21,23,1.53,0.035],[21,24,1.494,0.035]],"n":[[8,0,5,120.85,1.621],[8,0,1,117.63,1.608],[5,0,1,121.03,1],[6,1,2,121.95,1.172],[6,1,0,122.87,1],[2,1,0,114.79,1],[3,2,1,126.93,1],[7,3,4,125.34,1.176],[7,3,2,119.33,1.18],[4,3,2,114.7,1],[5,4,3,119.74,1],[4,5,0,121.65,1.267],[13,8,9,106.49,1.166],[13,8,0,108.31,1.184],[9,8,0,113.44,1.735],[11,9,10,111.95,2.626],[11,9,8,101.51,1.172],[10,9,8,110.58,2.795],[14,11,12,111,2.583],[14,11,9,111.95,2.626],[12,11,9,102.47,1],[15,12,13,109.55,1.502],[15,12,11,115.29,1.773],[13,12,11,105.26,1.283],[12,13,8,109.51,1.444],[16,15,12,109.05,2.309],[17,16,15,121.27,1],[20,17,19,105.97,1],[20,17,18,109.95,1],[19,17,18,113.21,3.603],[20,17,16,104.35,1],[19,17,16,110.83,1],[18,17,16,106.7,1],[21,20,17,123.4,3],[24,21,23,113.26,2.659],[24,21,22,113.26,2.659],[23,21,22,109.07,3.13],[24,21,20,112.01,1],[23,21,20,102.95,1],[22,21,20,102.95,1]],"t":[[11,9,8,0,152.77,30,1],[12,13,8,0,-138.13,30,1],[9,8,0,1,140.7,30,3],[13,8,0,1,-101.79,30,3],[9,8,0,5,-43.45,30,3],[13,8,0,5,74.06,30,3],[12,11,9,8,-38.32,30,1],[11,12,13,8,-8.52,30,1],[12,13,8,9,-16.29,30,1],[13,12,11,9,29.29,30,1],[13,8,9,11,34.11,30,1],[10,9,8,0,-87.5,30,1],[14,11,9,8,81.09,30,1],[15,12,13,8,115.22,30,1],[15,12,11,9,-90.67,30,1],[13,8,9,10,153.84,30,1],[12,11,9,10,-157.15,30,1],[14,11,12,13,-90.7,30,1],[14,11,9,10,-37.74,30,1],[16,15,12,11,-160.71,30,3],[16,15,12,13,81.73,30,3],[15,12,11,14,149.34,30,1],[17,16,15,12,-117.65,30,3],[18,17,16,15,-75.75,30,3],[19,17,16,15,51.55,30,2],[20,17,16,15,166.49,30,3],[21,20,17,16,137.2,30,3],[22,21,20,17,78.11,30,3],[23,21,20,17,-36.06,30,2],[24,21,20,17,-158.98,30,2],[21,20,17,18,21.74,30,3],[21,20,17,19,-104.53,30,2]],"c":[[8,0,9,13,-2.4493912621141734],[9,10,11,8,2.67415003820489],[11,14,9,12,-2.6315623237178367],[12,13,11,15,-2.4888799510192343]],"p":[[[0,1,2,3,4,5,6,7,8],0.02]]},"UTP":{"g":"ligand","a":["PA","O1A","O2A","O3A","O5'","PB","O1B","O2B","O3B","PG","O1G","O2G","O3G","C5'","C4'","O4'","C1'","C2'","O2'","C3'","O3'","N1","C6","C2","O2","N3","C4","O4","C5"],"e":["P","O","O","O","O","P","O","O","O","P","O","O","O","C","C","O","C","C","O","C","O","N","C","C","O","N","C","O","C"],"b":[[0,1,1.496,0.02],[0,2,1.498,0.02],[0,3,1.632,0.02],[0,4,1.652,0.02],[3,5,1.664,0.02],[4,13,1.408,0.02],[5,6,1.5,0.02],[5,7,1.502,0.02],[5,8,1.608,0.02],[8,9,1.726,0.02],[9,10,1.535,0.02],[9,11,1.522,0.02],[9,12,1.518,0.02],[13,14,1.514,0.02],[14,15,1.432,0.02],[14,19,1.527,0.02],[15,16,1.404,0.02],[16,17,1.525,0.02],[16,21,1.45,0.02],[17,18,1.401,0.02],[17,19,1.533,0.02],[19,20,1.405,0.02],[21,22,1.369,0.02],[21,23,1.386,0.02],[22,28,1.344,0.02],[23,24,1.213,0.02],[23,25,1.369,0.02],[25,26,1.39,0.02],[26,27,1.217,0.02],[26,28,1.439,0.02]],"n":[[4,0,3,100.86,3],[4,0,2,109.25,3],[3,0,2,111.89,3],[4,0,1,104.84,3],[3,0,1,106.3,3],[2,0,1,121.55,3],[5,3,0,133.62,3],[13,4,0,120.5,3],[8,5,7,111.4,3],[8,5,6,111.55,3],[7,5,6,119.49,3],[8,5,3,98.89,3],[7,5,3,103.69,3],[6,5,3,109.45,3],[9,8,5,127.83,3],[12,9,11,115.79,3],[12,9,10,114.09,3],[11,9,10,114.5,3],[12,9,8,105.38,3],[11,9,8,104.85,3],[10,9,8,99.87,3],[14,13,4,108.53,3],[19,14,15,106.27,3],[19,14,13,112.3,3],[15,14,13,110.22,3],[16,15,14,109.93,3],[21,16,17,116.42,3],[21,16,15,109.04,3],[17,16,15,105.09,3],[19,17,18,114.3,3],[19,17,16,100.05,3],[18,17,16,109.98,3],[20,19,17,111.24,3],[20,19,14,109.29,3],[17,19,14,101.86,3],[23,21,22,120.66,3],[23,21,16,117.58,3],[22,21,16,121.26,3],[28,22,21,123.13,3],[25,23,24,121.78,3],[25,23,21,114.72,3],[24,23,21,123.5,3],[26,25,23,128.29,3],[28,26,27,126.68,3],[28,26,25,113.02,3],[27,26,25,120.3,3],[26,28,22,120.1,3]],"t":[[17,16,15,14,-25.62,30,1],[21,16,15,14,-151.11,30,1],[16,17,19,14,-37.51,30,1],[17,19,14,15,24.14,30,1],[19,17,16,15,39.4,30,1],[22,21,16,15,78.95,30,2],[23,21,16,15,-92.98,30,2],[19,14,15,16,0.61,30,1],[22,21,16,17,-39.67,30,2],[23,21,16,17,148.4,30,2],[21,16,17,19,160.15,30,1],[16,15,14,13,122.54,30,1],[17,19,14,13,-96.44,30,1],[18,17,19,14,-154.95,30,1],[20,19,14,15,-93.61,30,1],[18,17,16,15,160.01,30,1],[20,19,17,16,78.83,30,1],[21,16,17,18,-79.25,30,1],[15,14,13,4,61.02,30,3],[19,14,13,4,179.3,30,3],[20,19,14,13,145.8,30,1],[20,19,17,18,-38.61,30,1],[14,13,4,0,-165.22,30,3],[6,5,3,0,-56.99,30,3],[7,5,3,0,174.45,30,3],[8,5,3,0,59.73,30,3],[5,3,0,1,145.15,30,3],[13,4,0,1,-159.59,30,3],[5,3,0,2,10.32,30,3],[13,4,0,2,-27.84,30,3],[13,4,0,3,90.14,30,3],[9,8,5,3,-167.81,30,3],[5,3,0,4,-105.71,30,3],[10,9,8,5,-158.9,30,3],[11,9,8,5,-40.11,30,3],[12,9,8,5,82.56,30,3],[9,8,5,6,-52.72,30,3],[9,8,5,7,83.61,30,3]],"c":[[14,13,15,19,-2.531213501667206],[16,15,21,17,-2.307121242446431],[17,18,16,19,-2.6086923694882347],[19,20,14,17,2.6884928839868025]],"p":[[[16,21,23,24,25],0.02],[[23,25,26,27,28],0.02]]},"CTP":{"g":"ligand","a":["N1","C2","N3","C4","C5","C6","O2","N4","C1'","C2'","O2'","C3'","C4'","O4'","O3'","C5'","O5'","PA","O1A","O2A","O3A","PB","O1B","O2B","O3B","PG","O1G","O2G","O3G"],"e":["N","C","N","C","C","C","O","N","C","C","O","C","C","O","O","C","O","P","O","O","O","P","O","O","O","P","O","O","O"],"b":[[0,1,1.409,0.02],[0,5,1.356,0.02],[0,8,1.45,0.02],[1,2,1.35,0.02],[1,6,1.224,0.02],[2,3,1.319,0.02],[3,4,1.426,0.02],[3,7,1.334,0.02],[4,5,1.346,0.02],[8,9,1.529,0.02],[8,13,1.403,0.02],[9,10,1.397,0.02],[9,11,1.528,0.02],[11,12,1.539,0.02],[11,14,1.407,0.02],[12,13,1.427,0.02],[12,15,1.515,0.02],[15,16,1.405,0.02],[16,17,1.66,0.02],[17,18,1.499,0.02],[17,19,1.499,0.02],[17,20,1.62,0.02],[20,21,1.675,0.02],[21,22,1.505,0.02],[21,23,1.505,0.02],[21,24,1.601,0.02],[24,25,1.751,0.02],[25,26,1.522,0.02],[25,27,1.521,0.02],[25,28,1.524,0.02]],"n":[[8,0,5,119.08,3],[8,0,1,120.41,3],[5,0,1,120.47,3],[6,1,2,122.36,3],[6,1,0,119.75,3],[2,1,0,117.89,3],[3,2,1,121.25,3],[7,3,4,119.65,3],[7,3,2,118.16,3],[4,3,2,122.2,3],[5,4,3,116.38,3],[4,5,0,121.74,3],[13,8,9,105.79,3],[13,8,0,109.38,3],[9,8,0,114.33,3],[11,9,10,116.5,3],[11,9,8,101.35,3],[10,9,8,109.22,3],[14,11,12,111.94,3],[14,11,9,108.05,3],[12,11,9,102.09,3],[15,12,13,110.42,3],[15,12,11,115.45,3],[13,12,11,106.43,3],[12,13,8,110.71,3],[16,15,12,110.9,3],[17,16,15,118.71,3],[20,17,19,107.14,3],[20,17,18,112.55,3],[19,17,18,120.17,3],[20,17,16,97.85,3],[19,17,16,108.02,3],[18,17,16,108.73,3],[21,20,17,131.92,3],[24,21,23,112.51,3],[24,21,22,111.99,3],[23,21,22,119.02,3],[24,21,20,98.19,3],[23,21,20,109.23,3],[22,21,20,103.29,3],[25,24,21,125.56,3],[28,25,27,115.35,3],[28,25,26,115.11,3],[27,25,26,115.08,3],[28,25,24,104.17,3],[27,25,24,101.06,3],[26,25,24,103.4,3]],"t":[[11,9,8,0,155.52,30,1],[12,13,8,0,-144.93,30,1],[9,8,0,1,127.98,30,3],[13,8,0,1,-113.62,30,3],[9,8,0,5,-54.22,30,3],[13,8,0,5,64.18,30,3],[12,11,9,8,-34.53,30,1],[11,12,13,8,-1.59,30,1],[12,13,8,9,-21.33,30,1],[13,12,11,9,23.49,30,1],[13,8,9,11,35.1,30,1],[10,9,8,0,-80.98,30,1],[14,11,9,8,83.61,30,1],[15,12,13,8,124.41,30,1],[15,12,11,9,-99.41,30,1],[13,8,9,10,158.6,30,1],[12,11,9,10,-152.9,30,1],[14,11,12,13,-91.84,30,1],[14,11,9,10,-34.76,30,1],[16,15,12,11,62.08,30,3],[16,15,12,13,-58.68,30,3],[15,12,11,14,145.26,30,1],[17,16,15,12,-142.55,30,3],[18,17,16,15,81.07,30,3],[19,17,16,15,-50.86,30,3],[20,17,16,15,-161.82,30,3],[21,20,17,16,-78.59,30,3],[22,21,20,17,157.59,30,3],[23,21,20,17,29.98,30,3],[24,21,20,17,-87.4,30,3],[21,20,17,18,35.51,30,3],[21,20,17,19,169.74,30,3],[25,24,21,20,167.61,30,3],[26,25,24,21,-93.92,30,3],[27,25,24,21,146.71,30,3],[28,25,24,21,26.76,30,3],[25,24,21,22,-84.42,30,3],[25,24,21,23,52.78,30,3]],"c":[[8,0,9,13,-2.351898579883497],[9,10,11,8,2.5196904267599285],[11,14,9,12,-2.7123743481428],[12,13,11,15,-2.4194581773568498]],"p":[[[0,1,2,3,4,5,6,7,8],0.02]]},"TTP":{"g":"ligand","a":["PA","O1A","O2A","O3A","PB","O1B","O2B","O3B","PG","O1G","O2G","O3G","O5'","C5'","C4'","O4'","C3'","O3'","C2'","C1'","N1","C2","O2","N3","C4","O4","C5","C5M","C6"],"e":["P","O","O","O","P","O","O","O","P","O","O","O","O","C","C","O","C","O","C","C","N","C","O","N","C","O","C","C","C"],"b":[[0,1,1.498,0.02],[0,2,1.501,0.02],[0,3,1.63,0.02],[0,12,1.653,0.02],[3,4,1.675,0.02],[4,5,1.503,0.02],[4,6,1.501,0.02],[4,7,1.604,0.02],[7,8,1.748,0.02],[8,9,1.524,0.02],[8,10,1.522,0.02],[8,11,1.522,0.02],[12,13,1.405,0.02],[13,14,1.516,0.02],[14,15,1.426,0.02],[14,16,1.533,0.02],[15,19,1.405,0.02],[16,17,1.412,0.02],[16,18,1.522,0.02],[18,19,1.523,0.02],[19,20,1.456,0.02],[20,21,1.377,0.02],[20,28,1.372,0.02],[21,22,1.214,0.02],[21,23,1.371,0.02],[23,24,1.385,0.02],[24,25,1.217,0.02],[24,26,1.449,0.02],[26,27,1.494,0.02],[26,28,1.344,0.02]],"n":[[12,0,3,97.12,3],[12,0,2,109.48,3],[3,0,2,110.71,3],[12,0,1,104.05,3],[3,0,1,111.25,3],[2,0,1,121.23,3],[4,3,0,126.92,3],[7,4,6,112.74,3],[7,4,5,111.75,3],[6,4,5,119.36,3],[7,4,3,97.82,3],[6,4,3,104.59,3],[5,4,3,107.86,3],[8,7,4,125.61,3],[11,8,10,114.89,3],[11,8,9,115.36,3],[10,8,9,115.04,3],[11,8,7,100.73,3],[10,8,7,103.83,3],[9,8,7,104.42,3],[13,12,0,122.43,3],[14,13,12,110.75,3],[16,14,15,106.22,3],[16,14,13,114.46,3],[15,14,13,110.34,3],[19,15,14,110.97,3],[18,16,17,112.11,3],[18,16,14,102.54,3],[17,16,14,107.42,3],[19,18,16,101.94,3],[20,19,18,114.35,3],[20,19,15,109.09,3],[18,19,15,106.31,3],[28,20,21,121.08,3],[28,20,19,119.49,3],[21,20,19,119.39,3],[23,21,22,121.86,3],[23,21,20,114.19,3],[22,21,20,123.94,3],[24,23,21,128.28,3],[26,24,25,125.35,3],[26,24,23,114.22,3],[25,24,23,120.42,3],[28,26,27,122.72,3],[28,26,24,117.99,3],[27,26,24,119.28,3],[26,28,20,124.17,3]],"t":[[18,19,15,14,-17.14,30,1],[20,19,15,14,-140.92,30,1],[19,18,16,14,-33.32,30,1],[18,16,14,15,24.49,30,1],[16,18,19,15,31.76,30,1],[21,20,19,15,-114.82,30,3],[28,20,19,15,62.95,30,3],[19,15,14,16,-4.84,30,1],[20,19,18,16,152.19,30,1],[21,20,19,18,126.31,30,3],[28,20,19,18,-55.92,30,3],[19,15,14,13,119.76,30,1],[18,16,14,13,-97.52,30,1],[17,16,14,15,-93.8,30,1],[19,18,16,17,81.61,30,1],[27,26,28,20,-179.1,30,1],[27,26,24,23,-179.25,30,1],[15,14,13,12,-60.83,30,3],[16,14,13,12,58.9,30,3],[17,16,14,13,144.18,30,1],[27,26,24,25,0.53,30,1],[14,13,12,0,-124.08,30,3],[5,4,3,0,16.63,30,3],[6,4,3,0,144.67,30,3],[7,4,3,0,-99.29,30,3],[4,3,0,1,-76.33,30,3],[13,12,0,1,172.43,30,3],[4,3,0,2,61.56,30,3],[13,12,0,2,41.48,30,3],[13,12,0,3,-73.5,30,3],[8,7,4,3,-159.48,30,3],[12,0,3,4,175.55,30,1],[9,8,7,4,-32.14,30,3],[10,8,7,4,88.75,30,3],[11,8,7,4,-152.05,30,3],[8,7,4,5,87.68,30,3],[8,7,4,6,-50.01,30,3]],"c":[[14,13,15,16,-2.456236035842466],[16,17,14,18,2.701978098216244],[19,15,20,18,-2.3489625541285952]],"p":[[[19,20,21,22,23,24,25,26,28],0.02]]},"DTP":{"g":"ligand","a":["PG","O1G","O2G","O3G","PB","O1B","O2B","O3B","PA","O1A","O2A","O3A","O5'","C5'","C4'","O4'","C3'","O3'","C2'","C1'","N9","C8","N7","C5","C6","N6","N1","C2","N3","C4"],"e":["P","O","O","O","P","O","O","O","P","O","O","O","O","C","C","O","C","O","C","C","N","C","N","C","C","N","N","C","N","C"],"b":[[0,1,1.491,0.02],[0,2,1.533,0.032],[0,3,1.533,0.028],[0,7,1.6,0.028],[4,5,1.477,0.022],[4,6,1.529,0.022],[4,7,1.592,0.03],[4,11,1.592,0.011],[8,9,1.477,0.011],[8,10,1.529,0.022],[8,11,1.592,0.03],[8,12,1.579,0.011],[12,13,1.443,0.01],[13,14,1.508,0.015],[14,15,1.444,0.011],[14,16,1.527,0.011],[15,19,1.418,0.012],[16,17,1.428,0.013],[16,18,1.523,0.01],[18,19,1.521,0.011],[19,20,1.457,0.012],[20,21,1.37,0.011],[20,29,1.374,0.01],[21,22,1.31,0.01],[22,23,1.387,0.01],[23,24,1.409,0.01],[23,29,1.388,0.01],[24,25,1.337,0.011],[24,26,1.35,0.014],[26,27,1.334,0.01],[27,28,1.334,0.011],[28,29,1.338,0.011]],"n":[[7,0,3,104.48,1.135],[7,0,2,104.48,1.135],[3,0,2,108.7,2.785],[7,0,1,110.47,1.644],[3,0,1,113.32,2.534],[2,0,1,113.32,2.534],[11,4,7,101.57,1.536],[11,4,6,106.94,1.88],[7,4,6,106.94,1.88],[11,4,5,111.24,2.719],[7,4,5,111.24,2.719],[6,4,5,114.42,3.527],[4,7,0,139.87,1],[12,8,11,102.67,2.38],[12,8,10,108.07,2.651],[11,8,10,106.94,1.88],[12,8,9,110.65,3.49],[11,8,9,111.24,2.719],[10,8,9,114.42,3.527],[8,11,4,136.83,1],[13,12,8,121.27,1],[14,13,12,108.83,2.328],[16,14,15,105.64,1.084],[16,14,13,114.72,1.915],[15,14,13,109.53,1.437],[19,15,14,109.55,1.311],[18,16,17,110.97,2.419],[18,16,14,102.59,1.017],[17,16,14,110.26,2.32],[19,18,16,102.57,1.36],[20,19,18,114.72,1.415],[20,19,15,108.17,1.038],[18,19,15,106.23,1.052],[29,20,21,105.72,1],[29,20,19,126.78,2.496],[21,20,19,126.87,2.531],[22,21,20,114.08,1],[23,22,21,103.68,1],[29,23,24,116.99,1],[29,23,22,110.69,1],[24,23,22,132.07,1.184],[26,24,25,118.11,1.227],[26,24,23,117.6,1],[25,24,23,123.59,1.076],[27,26,24,118.58,1.047],[28,27,26,128.69,1],[29,28,27,112.03,2.344],[28,29,23,126.8,1],[28,29,20,127.04,1.148],[23,29,20,105.76,1]],"t":[[14,13,12,8,-179.94,30,3],[5,4,7,0,60.07,30,1],[9,8,11,4,-59.91,30,2],[18,19,15,14,-26.38,30,1],[20,19,15,14,-145.82,30,1],[19,18,16,14,20.88,30,1],[18,16,14,15,-37,30,1],[16,18,19,15,1.99,30,1],[21,20,19,15,28.17,30,2],[29,20,19,15,-151.7,30,2],[19,15,14,16,39.93,30,1],[20,19,18,16,121.44,30,1],[21,20,19,18,-89.78,30,2],[29,20,19,18,90.35,30,2],[19,15,14,13,158.59,30,1],[18,16,14,13,-155.73,30,1],[17,16,14,15,-155.17,30,1],[19,18,16,17,139.1,30,1],[15,14,13,12,65.68,30,3],[16,14,13,12,179.98,30,3],[17,16,14,13,86.1,30,1],[4,7,0,1,59.98,30,3],[4,7,0,2,180,30,2],[4,7,0,3,-60.04,30,2],[8,11,4,5,-60.1,30,3],[8,11,4,6,59.93,30,2],[8,11,4,7,179.98,30,3],[13,12,8,9,59.96,30,3],[13,12,8,10,-60.01,30,2],[13,12,8,11,-179.92,30,3]],"c":[[14,13,15,16,-2.500057889759227],[16,17,14,18,2.6784426130268892],[19,15,20,18,-2.3867285389533497]],"p":[[[19,20,21,22,23,24,25,26,27,28,29],0.02]]},"DCP":{"g":"ligand","a":["N1","C2","N3","C4","C5","C6","O2","N4","C1'","C2'","C3'","C4'","O4'","O3'","C5'","O5'","PA","O1A","O2A","O3A","PB","O1B","O2B","O3B","PG","O1G","O2G","O3G"],"e":["N","C","N","C","C","C","O","N","C","C","C","C","O","O","C","O","P","O","O","O","P","O","O","O","P","O","O","O"],"b":[[0,1,1.407,0.02],[0,5,1.355,0.02],[0,8,1.46,0.02],[1,2,1.35,0.02],[1,6,1.222,0.02],[2,3,1.317,0.02],[3,4,1.429,0.02],[3,7,1.333,0.02],[4,5,1.347,0.02],[8,9,1.534,0.02],[8,12,1.398,0.02],[9,10,1.522,0.02],[10,11,1.534,0.02],[10,13,1.408,0.02],[11,12,1.42,0.02],[11,14,1.512,0.02],[14,15,1.413,0.02],[15,16,1.654,0.02],[16,17,1.497,0.02],[16,18,1.499,0.02],[16,19,1.632,0.02],[19,20,1.672,0.02],[20,21,1.505,0.02],[20,22,1.503,0.02],[20,23,1.604,0.02],[23,24,1.746,0.02],[24,25,1.522,0.02],[24,26,1.524,0.02],[24,27,1.522,0.02]],"n":[[8,0,5,118.99,3],[8,0,1,120.88,3],[5,0,1,120.12,3],[6,1,2,122.35,3],[6,1,0,119.48,3],[2,1,0,118.18,3],[3,2,1,121.29,3],[7,3,4,119.62,3],[7,3,2,118.31,3],[4,3,2,122.07,3],[5,4,3,116.21,3],[4,5,0,122.1,3],[12,8,9,107.67,3],[12,8,0,109.66,3],[9,8,0,115.82,3],[10,9,8,104.94,3],[13,10,11,112.96,3],[13,10,9,110.51,3],[11,10,9,102.36,3],[14,11,12,110.01,3],[14,11,10,113.38,3],[12,11,10,106.14,3],[11,12,8,110.48,3],[15,14,11,112.56,3],[16,15,14,119.95,3],[19,16,18,111.62,3],[19,16,17,106.39,3],[18,16,17,121.4,3],[19,16,15,101.42,3],[18,16,15,109.28,3],[17,16,15,104.72,3],[20,19,16,132.21,3],[23,20,22,111.52,3],[23,20,21,112.67,3],[22,20,21,118.84,3],[23,20,19,98.91,3],[22,20,19,103.52,3],[21,20,19,108.97,3],[24,23,20,125.87,3],[27,24,26,115.02,3],[27,24,25,115.09,3],[26,24,25,114.89,3],[27,24,23,100.91,3],[26,24,23,104.67,3],[25,24,23,103.79,3]],"t":[[10,9,8,0,115.39,30,1],[11,12,8,0,-138.25,30,1],[9,8,0,1,-56.22,30,3],[12,8,0,1,65.85,30,3],[9,8,0,5,125.28,30,3],[12,8,0,5,-112.66,30,3],[11,10,9,8,21.84,30,1],[10,11,12,8,25.98,30,1],[11,12,8,9,-11.44,30,1],[12,11,10,9,-29.14,30,1],[12,8,9,10,-7.73,30,1],[13,10,9,8,142.39,30,1],[14,11,12,8,149,30,1],[14,11,10,9,-150.01,30,1],[13,10,11,12,-147.98,30,1],[15,14,11,10,-170.64,30,3],[15,14,11,12,70.69,30,3],[14,11,10,13,91.15,30,1],[16,15,14,11,93.96,30,3],[17,16,15,14,-165.21,30,3],[18,16,15,14,-33.7,30,3],[19,16,15,14,84.26,30,3],[20,19,16,15,-100.64,30,3],[21,20,19,16,47.08,30,3],[22,20,19,16,174.47,30,3],[23,20,19,16,-70.72,30,3],[20,19,16,17,150.11,30,3],[20,19,16,18,15.62,30,3],[24,23,20,19,166.07,30,3],[25,24,23,20,-91.7,30,3],[26,24,23,20,29.11,30,3],[27,24,23,20,148.83,30,3],[24,23,20,21,51.1,30,3],[24,23,20,22,-85.49,30,3]],"c":[[8,0,9,12,-2.249152591913034],[10,13,11,9,2.5899880883311623],[11,12,10,14,-2.492395251294177]],"p":[[[0,1,2,3,4,5,6,7,8],0.02]]},"ACP":{"g":"ligand","a":["PG","O1G","O2G","O3G","PB","O1B","O2B","C3B","PA","O1A","O2A","O3A","O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'","N9","C8","N7","C5","C6","N6","N1","C2","N3","C4"],"e":["P","O","O","O","P","O","O","C","P","O","O","O","O","C","C","O","C","O","C","O","C","N","C","N","C","C","N","N","C","N","C"],"b":[[0,1,1.533,0.02],[0,2,1.537,0.02],[0,3,1.532,0.02],[0,7,1.875,0.02],[4,5,1.505,0.02],[4,6,1.507,0.02],[4,7,1.81,0.02],[4,11,1.698,0.02],[8,9,1.499,0.02],[8,10,1.505,0.02],[8,11,1.615,0.02],[8,12,1.659,0.02],[12,13,1.404,0.02],[13,14,1.513,0.02],[14,15,1.428,0.02],[14,16,1.528,0.02],[15,20,1.39,0.02],[16,17,1.401,0.02],[16,18,1.532,0.02],[18,19,1.401,0.02],[18,20,1.527,0.02],[20,21,1.463,0.02],[21,22,1.371,0.02],[21,30,1.364,0.02],[22,23,1.304,0.02],[23,24,1.369,0.02],[24,25,1.407,0.02],[24,30,1.386,0.02],[25,26,1.335,0.02],[25,27,1.338,0.02],[27,28,1.331,0.02],[28,29,1.321,0.02],[29,30,1.333,0.02]],"n":[[7,0,3,105.83,3],[7,0,2,104.06,3],[3,0,2,112.92,3],[7,0,1,105.33,3],[3,0,1,114.11,3],[2,0,1,113.42,3],[11,4,7,98.05,3],[11,4,6,106.65,3],[7,4,6,111.95,3],[11,4,5,105.99,3],[7,4,5,111.94,3],[6,4,5,119.6,3],[4,7,0,115.09,3],[12,8,11,93.75,3],[12,8,10,108.57,3],[11,8,10,111.58,3],[12,8,9,108.64,3],[11,8,9,112.28,3],[10,8,9,118.95,3],[8,11,4,125.06,3],[13,12,8,118.75,3],[14,13,12,110.02,3],[16,14,15,105.49,3],[16,14,13,112.6,3],[15,14,13,110.98,3],[20,15,14,111.46,3],[18,16,17,113.64,3],[18,16,14,102.34,3],[17,16,14,110.31,3],[20,18,19,107.45,3],[20,18,16,100.94,3],[19,18,16,110.95,3],[21,20,18,111.59,3],[21,20,15,109.19,3],[18,20,15,106.65,3],[30,21,22,106.4,3],[30,21,20,125.46,3],[22,21,20,127.93,3],[23,22,21,112.97,3],[24,23,22,104.63,3],[30,24,25,116.28,3],[30,24,23,110.75,3],[25,24,23,132.96,3],[27,25,26,119.32,3],[27,25,24,118.03,3],[26,25,24,122.65,3],[28,27,25,119.11,3],[29,28,27,128.46,3],[30,29,28,111.73,3],[29,30,24,126.4,3],[29,30,21,128.36,3],[24,30,21,105.24,3]],"t":[[14,13,12,8,-135.17,30,3],[5,4,7,0,52.82,30,1],[4,7,0,1,41.87,30,3],[9,8,11,4,48.75,30,1],[18,20,15,14,15.4,30,1],[21,20,15,14,-105.3,30,1],[20,18,16,14,35.01,30,1],[18,16,14,15,-27.45,30,1],[16,18,20,15,-31.72,30,1],[22,21,20,15,-2.17,30,2],[30,21,20,15,-176.07,30,2],[20,15,14,16,7.91,30,1],[21,20,18,16,87.44,30,1],[22,21,20,18,-119.81,30,2],[30,21,20,18,66.29,30,2],[20,15,14,13,130.14,30,1],[18,16,14,13,-148.63,30,1],[19,18,16,14,-78.64,30,1],[17,16,14,15,-148.69,30,1],[19,18,20,15,84.55,30,1],[20,18,16,17,153.94,30,1],[21,20,18,19,-156.29,30,1],[15,14,13,12,59.91,30,3],[16,14,13,12,177.91,30,3],[17,16,14,13,90.13,30,1],[19,18,16,17,40.29,30,1],[8,11,4,5,-97.16,30,3],[8,11,4,6,31.3,30,2],[8,11,4,7,147.17,30,3],[13,12,8,9,-80.61,30,3],[13,12,8,10,50.09,30,2],[13,12,8,11,164.35,30,3]],"c":[[14,13,15,16,-2.5127138169044128],[16,17,14,18,2.5689237349715888],[18,19,16,20,2.75289721393628],[20,15,21,18,-2.4156306186787133]],"p":[[[20,21,22,23,24,25,26,27,28,29,30],0.02]]},"APC":{"g":"ligand","a":["PG","O1G","O2G","O3G","PB","O1B","O2B","O3B","PA","O1A","O2A","C3A","O5'","C5'","C4'","O4'","C3'","O3'","C2'","O2'","C1'","N9","C8","N7","C5","C6","N6","N1","C2","N3","C4"],"e":["P","O","O","O","P","O","O","O","P","O","O","C","O","C","C","O","C","O","C","O","C","N","C","N","C","C","N","N","C","N","C"],"b":[[0,1,1.491,0.02],[0,2,1.533,0.032],[0,3,1.533,0.028],[0,7,1.6,0.028],[4,5,1.509,0.022],[4,6,1.558,0.025],[4,7,1.61,0.022],[4,11,1.822,0.022],[8,9,1.509,0.022],[8,10,1.558,0.025],[8,11,1.821,0.022],[8,12,1.577,0.022],[12,13,1.443,0.012],[13,14,1.508,0.015],[14,15,1.444,0.011],[14,16,1.526,0.011],[15,20,1.416,0.013],[16,17,1.423,0.011],[16,18,1.531,0.012],[18,19,1.423,0.013],[18,20,1.531,0.012],[20,21,1.459,0.014],[21,22,1.37,0.012],[21,30,1.374,0.01],[22,23,1.31,0.01],[23,24,1.387,0.01],[24,25,1.409,0.01],[24,30,1.388,0.01],[25,26,1.337,0.011],[25,27,1.35,0.014],[27,28,1.334,0.01],[28,29,1.334,0.011],[29,30,1.338,0.011]],"n":[[7,0,3,104.48,1.135],[7,0,2,104.48,1.135],[3,0,2,108.7,2.785],[7,0,1,110.47,1.644],[3,0,1,113.32,2.534],[2,0,1,113.32,2.534],[11,4,7,109.47,3],[11,4,6,109.52,3],[7,4,6,109.45,3],[11,4,5,109.47,3],[7,4,5,109.45,3],[6,4,5,111.98,4.307],[4,7,0,106.84,3],[12,8,11,109.56,3],[12,8,10,104.02,4.312],[11,8,10,109.46,3],[12,8,9,110.24,4.525],[11,8,9,109.47,3],[10,8,9,111.98,4.307],[8,11,4,109.48,3],[13,12,8,106.85,3],[14,13,12,108.83,2.328],[16,14,15,105.22,1.298],[16,14,13,115.19,1.76],[15,14,13,109.53,1.437],[20,15,14,109.4,1.607],[18,16,17,111.83,2.669],[18,16,14,102.49,1],[17,16,14,111.06,2.498],[20,18,19,110.58,2.794],[20,18,16,101.56,1.191],[19,18,16,111.83,2.669],[21,20,18,114.08,1.531],[21,20,15,108.36,1.26],[18,20,15,106.53,1.175],[30,21,22,105.72,1],[30,21,20,126.88,1.798],[22,21,20,126.78,1.942],[23,22,21,114.08,1],[24,23,22,103.68,1],[30,24,25,116.99,1],[30,24,23,110.69,1],[25,24,23,132.07,1.184],[27,25,26,118.11,1.227],[27,25,24,117.6,1],[26,25,24,123.59,1.076],[28,27,25,118.58,1.047],[29,28,27,128.69,1],[30,29,28,112.03,2.344],[29,30,24,126.8,1],[29,30,21,127.04,1.148],[24,30,21,105.76,1]],"t":[[14,13,12,8,179.98,30,3],[5,4,7,0,-60,30,1],[9,8,11,4,-59.99,30,1],[8,11,4,5,60.01,30,3],[18,20,15,14,-40.41,30,1],[21,20,15,14,-159.36,30,1],[20,18,16,14,0.16,30,1],[18,16,14,15,-24.09,30,1],[16,18,20,15,23.81,30,1],[22,21,20,15,27.09,30,2],[30,21,20,15,-152.94,30,2],[20,15,14,16,40.48,30,1],[21,20,18,16,142.75,30,1],[22,21,20,18,-88.47,30,2],[30,21,20,18,91.5,30,2],[20,15,14,13,159.47,30,1],[18,16,14,13,-142.96,30,1],[19,18,16,14,-118.81,30,1],[17,16,14,15,-142.75,30,1],[19,18,20,15,142.58,30,1],[20,18,16,17,118.82,30,1],[21,20,18,19,-98.48,30,1],[15,14,13,12,61.42,30,3],[16,14,13,12,176.89,30,3],[17,16,14,13,98.38,30,1],[19,18,16,17,-0.16,30,1],[4,7,0,1,60,30,3],[4,7,0,2,-179.96,30,2],[4,7,0,3,-59.99,30,2],[13,12,8,9,59.99,30,3],[13,12,8,10,-59.96,30,2],[13,12,8,11,-179.99,30,3]],"c":[[14,13,15,16,-2.494339735412076],[16,17,14,18,2.634652331202375],[18,19,16,20,2.680047713904946],[20,15,21,18,-2.4093130704898713]],"p":[[[20,21,22,23,24,25,26,27,28,29,30],0.02]]},"ACO":{"g":"ligand","a":["N1A","C2A","N3A","C4A","C5A","C6A","N6A","N7A","C8A","N9A","C1B","C2B","O2B","C3B","O3B","P3B","O7A","O8A","O9A","C4B","O4B","C5B","O5B","P1A","O1A","O2A","O3A","P2A","O4A","O5A","O6A","CBP","CCP","CDP","CEP","CAP","OAP","C9P","O9P","N8P","C7P","C6P","C5P","O5P","N4P","C3P","C2P","S1P","C","O","CH3"],"e":["N","C","N","C","C","C","N","N","C","N","C","C","O","C","O","P","O","O","O","C","O","C","O","P","O","O","O","P","O","O","O","C","C","C","C","C","O","C","O","N","C","C","C","O","N","C","C","S","C","O","C"],"b":[[0,1,1.334,0.02],[0,5,1.35,0.011],[1,2,1.334,0.01],[2,3,1.338,0.011],[3,4,1.388,0.012],[3,9,1.374,0.011],[4,5,1.409,0.01],[4,7,1.387,0.01],[5,6,1.337,0.01],[7,8,1.31,0.014],[8,9,1.37,0.01],[9,10,1.459,0.01],[10,11,1.531,0.012],[10,20,1.416,0.014],[11,12,1.423,0.011],[11,13,1.527,0.012],[13,14,1.444,0.012],[13,19,1.527,0.01],[14,15,1.572,0.015],[15,16,1.491,0.02],[15,17,1.533,0.032],[15,18,1.533,0.028],[19,20,1.444,0.028],[19,21,1.508,0.011],[21,22,1.443,0.011],[22,23,1.579,0.015],[23,24,1.477,0.01],[23,25,1.529,0.022],[23,26,1.592,0.03],[26,27,1.592,0.011],[27,28,1.477,0.011],[27,29,1.529,0.022],[27,30,1.579,0.03],[30,32,1.436,0.01],[31,32,1.525,0.014],[31,33,1.533,0.01],[31,34,1.533,0.013],[31,35,1.55,0.013],[35,36,1.418,0.01],[35,37,1.522,0.015],[37,38,1.227,0.01],[37,39,1.333,0.013],[39,40,1.456,0.012],[40,41,1.515,0.011],[41,42,1.509,0.021],[42,43,1.228,0.012],[42,44,1.331,0.012],[44,45,1.456,0.011],[45,46,1.517,0.011],[46,47,1.818,0.01],[47,48,1.767,0.019],[48,49,1.2,0.013],[48,50,1.5,0.01]],"n":[[5,0,1,118.58,1.047],[2,1,0,128.69,1],[3,2,1,112.03,2.344],[9,3,4,105.76,1],[9,3,2,127.04,1.148],[4,3,2,126.8,1],[7,4,5,132.07,1.184],[7,4,3,110.69,1],[5,4,3,116.99,1],[6,5,4,123.59,1.076],[6,5,0,118.11,1.227],[4,5,0,117.6,1],[8,7,4,103.68,1],[9,8,7,114.08,1],[10,9,8,126.78,1.942],[10,9,3,126.88,1.798],[8,9,3,105.72,1],[20,10,11,106.53,1.175],[20,10,9,108.36,1.26],[11,10,9,114.08,1.531],[13,11,12,110.96,2.888],[13,11,10,100.55,1.117],[12,11,10,110.58,2.794],[19,13,14,109.5,1.711],[19,13,11,103.03,1.28],[14,13,11,109.83,2.877],[15,14,13,121.12,1],[18,15,17,108.7,2.785],[18,15,16,113.32,2.534],[17,15,16,113.32,2.534],[18,15,14,107.65,1.94],[17,15,14,107.65,1.94],[16,15,14,107.97,1],[21,19,20,109.53,1.437],[21,19,13,114.98,2.006],[20,19,13,104.61,1.57],[19,20,10,109.4,1.607],[22,21,19,108.83,2.328],[23,22,21,121.27,1],[26,23,25,106.94,1.88],[26,23,24,111.24,2.719],[25,23,24,114.42,3.527],[26,23,22,102.67,2.38],[25,23,22,108.07,2.651],[24,23,22,110.65,3.49],[27,26,23,136.83,1],[30,27,29,108.07,2.651],[30,27,28,110.65,3.49],[29,27,28,114.42,3.527],[30,27,26,102.67,2.38],[29,27,26,106.94,1.88],[28,27,26,111.24,2.719],[32,30,27,106.81,3],[35,31,34,108.75,1.652],[35,31,33,108.75,1.652],[34,31,33,109.05,1.521],[35,31,32,109.5,3],[34,31,32,108.47,1.288],[33,31,32,108.47,1.288],[31,32,30,109.49,3],[37,35,36,110.28,1],[37,35,31,114.53,1],[36,35,31,110.95,2.16],[39,37,38,123.12,1.363],[39,37,35,117.51,1],[38,37,35,120.56,2.162],[40,39,37,122.54,1.285],[41,40,39,111.96,1.263],[42,41,40,112.11,1.317],[44,42,43,123.18,1.181],[44,42,41,116.41,1.48],[43,42,41,121.95,1.424],[45,44,42,122.78,1.386],[46,45,44,112.2,1.972],[47,46,45,109.46,3],[48,47,46,101.25,1],[50,48,49,124.3,1],[50,48,47,112.98,1],[49,48,47,123.01,1.084]],"t":[[16,15,14,13,59.99,30,3],[24,23,22,21,60.04,30,3],[28,27,26,23,-60.01,30,3],[31,32,30,27,179.95,30,3],[33,31,32,30,60.04,30,2],[41,40,39,37,179.99,30,3],[42,41,40,39,180,30,3],[43,42,41,40,0.03,30,3],[46,45,44,42,179.95,30,3],[47,46,45,44,179.99,30,3],[49,48,47,46,-0.02,30,3],[11,10,9,3,94.06,30,2],[20,10,9,3,-151.79,30,2],[11,10,9,8,-85.58,30,2],[20,10,9,8,28.57,30,2],[13,11,10,9,155.68,30,1],[19,20,10,9,-158.71,30,1],[19,13,11,10,-21.01,30,1],[13,19,20,10,26.44,30,1],[19,20,10,11,-40.1,30,1],[20,19,13,11,-1.9,30,1],[20,10,11,13,37.13,30,1],[12,11,10,9,-86.22,30,1],[14,13,11,10,97.88,30,1],[21,19,20,10,145.95,30,1],[21,19,13,11,-121.39,30,1],[20,10,11,12,155.24,30,1],[19,13,11,12,-139.13,30,1],[20,19,13,14,-120.6,30,1],[15,14,13,11,121.5,30,3],[14,13,11,12,-20.24,30,1],[22,21,19,13,179.67,30,3],[21,19,13,14,119.91,30,1],[19,13,14,15,-123.78,30,1],[22,21,19,20,61.7,30,3],[27,26,23,22,-179.95,30,3],[27,26,23,24,-59.99,30,3],[27,26,23,25,60.01,30,2],[32,30,27,26,179.98,30,3],[32,30,27,28,60.03,30,3],[32,30,27,29,-59.97,30,2],[38,37,35,31,-105.79,30,3],[39,37,35,31,74.23,30,3],[36,35,31,32,55.05,30,3],[37,35,31,32,175.05,30,3],[36,35,31,33,175.02,30,3],[37,35,31,33,-64.98,30,3],[36,35,31,34,-65.01,30,3],[37,35,31,34,54.99,30,3],[38,37,35,36,14.24,30,3],[39,37,35,36,-165.74,30,3],[48,47,46,45,-179.98,30,3]],"c":[[10,9,11,20,-2.4093130704898713],[11,12,13,10,2.7208356639980527],[13,14,19,11,2.7593139609538286],[19,20,13,21,-2.521531025862157],[35,31,36,37,-2.309760900790009]],"p":[[[47,48,49,50],0.02],[[0,1,2,3,4,5,6,7,8,9,10],0.02],[[41,42,43,44,45],0.02],[[35,37,38,39,40],0.02]]},"BTN":{"g":"ligand","a":["C11","O11","O12","C10","C9","C8","C7","C2","S1","C6","C5","N1","C3","O3","N2","C4"],"e":["C","O","O","C","C","C","C","C","S","C","C","N","C","O","N","C"],"b":[[0,1,1.248,0.02],[0,2,1.249,0.02],[0,3,1.544,0.02],[3,4,1.522,0.02],[4,5,1.524,0.02],[5,6,1.524,0.02],[6,7,1.517,0.02],[7,8,1.824,0.02],[7,15,1.534,0.02],[8,9,1.812,0.02],[9,10,1.534,0.02],[10,11,1.439,0.02],[10,15,1.558,0.02],[11,12,1.358,0.02],[12,13,1.22,0.02],[12,14,1.362,0.02],[14,15,1.44,0.02]],"n":[[3,0,2,116.15,3],[3,0,1,117.41,3],[2,0,1,126.39,3],[4,3,0,115.89,3],[5,4,3,113.28,3],[6,5,4,112.56,3],[7,6,5,113.73,3],[15,7,8,104.37,3],[15,7,6,114.86,3],[8,7,6,112.98,3],[9,8,7,88.98,3],[10,9,8,106.42,3],[15,10,11,102.37,3],[15,10,9,108.86,3],[11,10,9,113.61,3],[12,11,10,113.86,3],[14,12,13,126.4,3],[14,12,11,107.06,3],[13,12,11,126.53,3],[15,14,12,113.56,3],[14,15,10,102.6,3],[14,15,7,113.12,3],[10,15,7,108.57,3]],"t":[[10,9,8,7,40.47,30,1],[7,6,5,4,-173.4,30,3],[5,4,3,0,-66.95,30,3],[4,3,0,1,-27.04,30,3],[6,5,4,3,-176.94,30,3],[9,10,15,7,-6.48,30,1],[11,10,15,7,-127.02,30,1],[12,14,15,7,122.56,30,1],[10,15,7,8,35.24,30,1],[14,15,7,8,-77.94,30,1],[11,10,9,8,87.83,30,1],[15,10,9,8,-25.52,30,1],[15,7,8,9,-43.84,30,1],[12,11,10,9,-110.47,30,1],[14,15,10,9,113.49,30,1],[9,8,7,6,-169.29,30,1],[10,15,7,6,159.49,30,1],[14,15,7,6,46.31,30,1],[8,7,6,5,-62.2,30,3],[15,7,6,5,178.23,30,3]],"c":[[7,6,8,15,3.08362756846554],[10,11,15,9,2.737837724112336],[15,14,7,10,2.758100440170004]],"p":[[[10,11,12,13,14,15],0.02],[[0,1,2,3],0.02]]},"FOL":{"g":"non-polymer","a":["O2","CT","O1","CA","CB","CG","CD","OE2","OE1","N","C","O","C11","C16","C15","C14","C13","C12","N10","C9","C6","N5","C7","N8","C8A","N1","C4A","C4","O4","N3","C2","NA2"],"e":["O","C","O","C","C","C","C","O","O","N","C","O","C","C","C","C","C","C","N","C","C","N","C","N","C","N","C","C","O","N","C","N"],"b":[[25,30,1.337,0.02],[25,24,1.337,0.02],[31,30,1.355,0.02],[30,29,1.35,0.02],[29,27,1.35,0.02],[28,27,1.25,0.02],[27,26,1.49,0.02],[26,21,1.35,0.02],[26,24,1.49,0.02],[21,20,1.35,0.02],[22,20,1.39,0.02],[20,19,1.511,0.02],[23,22,1.337,0.02],[24,23,1.35,0.02],[19,18,1.45,0.02],[18,15,1.35,0.02],[12,17,1.39,0.02],[13,12,1.39,0.02],[12,10,1.5,0.02],[17,16,1.39,0.02],[16,15,1.39,0.02],[15,14,1.39,0.02],[14,13,1.39,0.02],[11,10,1.22,0.02],[10,9,1.33,0.02],[9,3,1.45,0.02],[4,3,1.524,0.02],[3,1,1.5,0.02],[5,4,1.524,0.02],[6,5,1.51,0.02],[8,6,1.25,0.02],[7,6,1.25,0.02],[2,1,1.25,0.02],[1,0,1.25,0.02]],"n":[[0,1,2,123,3],[0,1,3,118.5,3],[2,1,3,118.5,3],[1,3,4,109.47,3],[1,3,9,111.6,3],[4,3,9,110,3],[3,4,5,111,3],[4,5,6,109.47,3],[5,6,7,118.5,3],[5,6,8,118.5,3],[7,6,8,123,3],[3,9,10,121.5,3],[9,10,11,123,3],[9,10,12,120,3],[11,10,12,120.5,3],[10,12,13,120,3],[10,12,17,120,3],[13,12,17,120,3],[12,13,14,120,3],[13,14,15,120,3],[14,15,16,120,3],[14,15,18,120,3],[16,15,18,120,3],[15,16,17,120,3],[16,17,12,120,3],[15,18,19,120,3],[18,19,20,109.5,3],[19,20,21,120,3],[19,20,22,120,3],[21,20,22,120,3],[20,21,26,120,3],[20,22,23,120,3],[22,23,24,120,3],[23,24,25,120,3],[23,24,26,120,3],[25,24,26,120,3],[24,25,30,120,3],[24,26,27,120,3],[24,26,21,120,3],[27,26,21,120,3],[26,27,28,120,3],[26,27,29,120,3],[28,27,29,120,3],[27,29,30,120,3],[29,30,31,120,3],[29,30,25,120,3],[31,30,25,120,3]],"t":[[0,1,3,9,-30.01,20,3],[1,3,4,5,-179.91,20,3],[3,4,5,6,179.99,20,3],[4,5,6,8,-0.06,20,3],[1,3,9,10,-89.97,20,3],[9,10,12,13,-0.09,20,1],[14,15,18,19,-0.23,20,1],[15,18,19,20,179.99,20,3],[18,19,20,22,179.98,20,2]],"c":[[3,9,4,1,-2.4637755733355298]],"p":[[[25,30,24,29,27,31,28,26,21,20,22,23,19],0.02],[[12,17,13,10,16,15,14,18],0.02],[[10,12,11,9],0.02],[[6,5,8,7],0.02],[[1,3,2,0],0.02]]},"THF":{"g":"ligand","a":["N1","C2","NA2","N3","C4","O4","C4A","N5","C6","C7","N8","C8A","C9","N10","C11","C12","C13","C14","C15","C16","O","N","CA","CB","CG","CD","OE1","OE2","CT","O1","O2","CP1","O3","C"],"e":["N","C","N","N","C","O","C","N","C","C","N","C","C","N","C","C","C","C","C","C","O","N","C","C","C","C","O","O","C","O","O","C","O","C"],"b":[[0,1,1.349,0.02],[0,11,1.372,0.02],[1,2,1.343,0.02],[1,3,1.309,0.02],[3,4,1.362,0.02],[4,5,1.228,0.02],[4,6,1.465,0.02],[6,7,1.383,0.02],[6,11,1.358,0.02],[7,8,1.448,0.02],[7,31,1.441,0.02],[8,9,1.508,0.02],[8,12,1.531,0.02],[9,10,1.275,0.02],[10,11,1.375,0.02],[12,13,1.438,0.02],[13,17,1.365,0.02],[14,15,1.398,0.02],[14,19,1.392,0.02],[14,33,1.489,0.02],[15,16,1.377,0.02],[16,17,1.406,0.02],[17,18,1.402,0.02],[18,19,1.385,0.02],[33,20,1.229,0.02],[33,21,1.34,0.02],[21,22,1.444,0.02],[22,23,1.529,0.02],[22,28,1.551,0.02],[23,24,1.521,0.02],[24,25,1.54,0.02],[25,26,1.247,0.02],[25,27,1.25,0.02],[28,29,1.248,0.02],[28,30,1.242,0.02],[31,32,1.404,0.02]],"n":[[11,0,1,119.79,3],[3,1,2,119.7,3],[3,1,0,122.8,3],[2,1,0,117.47,3],[4,3,1,121.43,3],[6,4,5,121.62,3],[6,4,3,117.19,3],[5,4,3,121.19,3],[11,6,7,117.91,3],[11,6,4,118.76,3],[7,6,4,123.29,3],[31,7,8,119.66,3],[31,7,6,122.2,3],[8,7,6,114.75,3],[12,8,9,110.24,3],[12,8,7,112.35,3],[9,8,7,108.5,3],[10,9,8,122.1,3],[11,10,9,116.31,3],[10,11,6,123.24,3],[10,11,0,116.67,3],[6,11,0,119.98,3],[13,12,8,109.55,3],[17,13,12,122.28,3],[33,14,19,123.85,3],[33,14,15,118.65,3],[19,14,15,117.5,3],[16,15,14,121.52,3],[17,16,15,120.91,3],[18,17,16,117.74,3],[18,17,13,122.53,3],[16,17,13,119.71,3],[19,18,17,120.56,3],[18,19,14,121.75,3],[22,21,33,122.49,3],[28,22,23,110.6,3],[28,22,21,112.65,3],[23,22,21,109.89,3],[24,23,22,113.77,3],[25,24,23,115.55,3],[27,25,26,126.22,3],[27,25,24,115.87,3],[26,25,24,117.91,3],[30,28,29,127.21,3],[30,28,22,117.98,3],[29,28,22,114.8,3],[32,31,7,112.73,3],[21,33,20,122.34,3],[21,33,14,116.76,3],[20,33,14,120.84,3]],"t":[[8,7,6,4,151.44,30,1],[32,31,7,6,119.3,30,3],[17,13,12,8,-179.77,30,3],[20,33,14,15,-21.19,30,2],[25,24,23,22,-175.93,30,3],[26,25,24,23,5.74,30,3],[9,10,11,0,-164.25,30,1],[9,8,7,6,45.1,30,1],[9,10,11,6,19.63,30,1],[10,9,8,7,-36.11,30,1],[12,8,7,6,-77.05,30,1],[31,7,8,9,-114.58,30,1],[12,8,9,10,87.32,30,1],[13,12,8,7,-56.75,30,3],[13,12,8,9,-177.91,30,3],[31,7,8,12,123.26,30,1],[24,23,22,21,-60.1,30,3],[29,28,22,21,168.91,30,2],[30,28,22,21,-12.28,30,2],[33,21,22,23,165.78,30,3],[29,28,22,23,-67.68,30,2],[30,28,22,23,111.14,30,2],[28,22,23,24,174.91,30,2],[33,21,22,28,-70.42,30,3]],"c":[[8,7,9,12,2.482773295408254],[22,21,23,28,-2.469294872446901]],"p":[[[13,14,15,16,17,18,19,33],0.02],[[24,25,26,27],0.02],[[22,28,29,30],0.02],[[14,20,21,22,33],0.02],[[0,1,2,3,4,5,6,7,10,11],0.02]]},"RET":{"g":"ligand","a":["C1","C2","C3","C4","C5","C6","C7","C8","C9","C10","C11","C12","C13","C14","C15","O1","C16","C17","C18","C19","C20"],"e":["C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","O","C","C","C","C","C"],"b":[[0,1,1.537,0.02],[0,5,1.531,0.02],[0,16,1.537,0.02],[0,17,1.537,0.02],[1,2,1.514,0.02],[2,3,1.515,0.02],[3,4,1.501,0.02],[4,5,1.356,0.02],[4,18,1.508,0.02],[5,6,1.459,0.02],[6,7,1.349,0.02],[7,8,1.45,0.02],[8,9,1.359,0.02],[8,19,1.498,0.02],[9,10,1.433,0.02],[10,11,1.352,0.02],[11,12,1.446,0.02],[12,13,1.359,0.02],[12,20,1.5,0.02],[13,14,1.448,0.02],[14,15,1.218,0.02]],"n":[[17,0,16,109.83,3],[17,0,5,110.87,3],[16,0,5,111.21,3],[17,0,1,108.65,3],[16,0,1,105.8,3],[5,0,1,110.34,3],[2,1,0,112.83,3],[3,2,1,108.93,3],[4,3,2,114.2,3],[18,4,5,123.73,3],[18,4,3,112.78,3],[5,4,3,123.47,3],[6,5,4,117.3,3],[6,5,0,120.92,3],[4,5,0,121.78,3],[7,6,5,129.79,3],[8,7,6,124.53,3],[19,8,9,123.65,3],[19,8,7,118.85,3],[9,8,7,117.5,3],[10,9,8,127.06,3],[11,10,9,122.68,3],[12,11,10,125.17,3],[20,12,13,124.24,3],[20,12,11,117.92,3],[13,12,11,117.84,3],[14,13,12,125.85,3],[15,14,13,123.39,3]],"t":[[3,2,1,0,-62.54,30,1],[3,4,5,0,-4.54,30,1],[4,5,0,1,-13.67,30,1],[4,3,2,1,42.4,30,1],[5,0,1,2,47.45,30,1],[5,4,3,2,-10.51,30,1],[7,6,5,0,15.93,30,2],[9,8,7,6,-177.92,30,2],[11,10,9,8,-179.46,30,2],[13,12,11,10,-179.39,30,2],[15,14,13,12,179.8,30,2]],"c":[],"p":[[[5,6,7,8],0.02],[[7,8,9,10,19],0.02],[[9,10,11,12],0.02],[[11,12,13,14,20],0.02]]},"BCL":{"g":"non-polymer","a":["MG","NA","NB","NC","ND","C1A","C4A","C1B","C4B","C1C","C4C","C1D","C4D","CHA","C2A","CHB","C3A","C2B","CHC","C3B","C2C","CHD","C3C","C2D","C3D","CBD","CAA","CMA","CMB","CAB","CMC","CAC","CMD","CAD","CGD","CBA","OBB","CBB","CBC","OBD","O1D","O2D","CGA","CED","O1A","O2A","C1","C2","C3","C4","C5","C6","C7","C8","C9","C10","C11","C12","C13","C14","C15","C16","C17","C18","C19","C20"],"e":["MG","N","N","N","N","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","O","C","C","O","O","O","C","C","O","O","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C"],"b":[[0,1,2.17,0.024],[0,2,2.066,0.022],[0,3,2.136,0.026],[0,4,2.034,0.024],[1,5,1.386,0.024],[1,6,1.388,0.019],[2,7,1.393,0.016],[2,8,1.366,0.02],[3,9,1.368,0.022],[3,10,1.378,0.018],[4,11,1.399,0.023],[4,12,1.367,0.019],[13,5,1.368,0.02],[13,12,1.402,0.026],[13,25,1.533,0.023],[15,7,1.406,0.028],[15,6,1.383,0.021],[18,9,1.405,0.023],[18,8,1.405,0.022],[21,11,1.427,0.022],[21,10,1.38,0.018],[16,27,1.527,0.024],[17,28,1.518,0.029],[20,30,1.521,0.028],[23,32,1.511,0.029],[5,14,1.499,0.031],[7,17,1.407,0.022],[9,20,1.485,0.021],[11,23,1.418,0.026],[16,14,1.538,0.026],[16,6,1.497,0.025],[19,17,1.394,0.027],[19,8,1.449,0.026],[22,20,1.535,0.027],[22,10,1.509,0.025],[24,23,1.396,0.027],[24,12,1.395,0.022],[29,19,1.446,0.026],[29,36,1.244,0.025],[29,37,1.51,0.023],[31,22,1.551,0.03],[31,38,1.513,0.028],[33,24,1.419,0.022],[33,39,1.25,0.028],[33,25,1.555,0.026],[34,25,1.47,0.022],[34,40,1.216,0.024],[34,41,1.324,0.021],[41,43,1.454,0.027],[26,14,1.538,0.028],[26,35,1.535,0.036],[42,44,1.181,0.046],[42,35,1.492,0.025],[42,45,1.313,0.045],[45,46,1.461,0.031],[46,47,1.521,0.033],[47,48,1.311,0.034],[48,49,1.525,0.033],[48,50,1.531,0.031],[50,51,1.526,0.036],[51,52,1.528,0.026],[52,53,1.529,0.029],[53,54,1.543,0.033],[53,55,1.537,0.028],[55,56,1.518,0.037],[56,57,1.531,0.032],[57,58,1.537,0.027],[58,59,1.528,0.033],[58,60,1.538,0.038],[60,61,1.523,0.053],[61,62,1.537,0.036],[62,63,1.518,0.039],[63,64,1.54,0.029],[63,65,1.535,0.026]],"n":[[2,0,3,89.421,1.187],[3,0,4,85.238,0.998],[4,0,1,88.022,1.289],[1,0,2,89.857,1.237],[2,0,4,157.699,2.513],[1,0,3,160.516,2.841],[0,2,7,125.099,2.472],[0,2,8,126.393,2.24],[0,3,9,124.374,2.138],[0,3,10,127.763,1.924],[0,4,11,132.07,1.259],[0,4,12,122.672,2.055],[0,1,5,128.387,1.598],[0,1,6,122.581,1.32],[7,2,8,106.334,2.305],[9,3,10,107.575,2],[11,4,12,103.855,1.435],[5,1,6,108.281,1.585],[2,7,17,110.226,2.353],[2,8,19,110.167,1.57],[3,9,20,113.015,2.161],[3,10,22,111.443,2.046],[4,11,23,111.341,1.473],[4,12,24,112.354,1.939],[1,5,14,111.654,1.35],[1,6,16,111.312,1.557],[7,17,19,107.531,2.057],[17,19,8,105.631,1.798],[9,20,22,102.185,1.726],[20,22,10,102.692,2.171],[11,23,24,105.179,1.76],[23,24,12,107.129,2.315],[5,14,16,102.787,1.578],[14,16,6,103.112,1.487],[2,7,15,122.924,2.235],[2,8,18,122.043,1.744],[3,9,18,122.476,2.134],[3,10,21,123.877,1.801],[4,11,21,119.659,1.866],[4,12,13,131.01,1.782],[1,5,13,119.857,2.376],[1,6,15,123.75,1.774],[8,18,9,131.304,2.545],[10,21,11,128.341,2.006],[12,13,5,127.585,1.995],[6,15,7,131.496,2.737],[15,7,17,126.68,1.952],[15,6,16,124.899,2.086],[18,8,19,127.675,1.764],[18,9,20,124.154,2.158],[21,10,22,124.438,2.648],[21,11,23,128.909,2.314],[13,12,24,116.567,1.915],[13,5,14,128.495,2.095],[19,17,28,128.534,1.935],[7,17,28,123.797,2.596],[17,19,29,128.208,3.71],[8,19,29,125.76,3.673],[22,20,30,113.796,3.04],[9,20,30,113.112,2.933],[20,22,31,113.573,3.195],[10,22,31,113.639,3.291],[11,23,32,125.574,1.828],[24,23,32,129.131,2.145],[23,24,33,145.865,2.31],[12,24,33,106.783,1.561],[12,13,25,103.973,1.963],[5,13,25,128.227,1.821],[5,14,26,112.877,3.502],[16,14,26,112.996,2.198],[14,16,27,112.02,2.219],[6,16,27,111.357,2.908],[37,29,19,120.431,2.406],[36,29,19,122.7,2.784],[36,29,37,116.787,2.391],[22,31,38,112.963,2.763],[24,33,25,108.151,1.718],[13,25,34,115.341,3.068],[13,25,33,103.967,1.913],[33,25,34,110.752,2.7],[14,26,35,113.778,3.869],[26,35,42,113.96,3.883],[34,41,43,117.208,3.254],[24,33,39,130.608,2.001],[39,33,25,121.083,1.607],[40,34,41,121.14,2.843],[40,34,25,125.256,3.13],[25,34,41,113.471,2.645],[35,42,44,125.499,3.249],[42,45,46,116.115,4.272],[44,42,45,121.023,5.294],[35,42,45,113.434,4.742],[45,46,47,105.491,2.362],[46,47,48,123.376,4.409],[47,48,49,124.964,2.798],[47,48,50,120.746,3.084],[50,48,49,114.057,3.271],[48,50,51,115.946,2.789],[50,51,52,112.014,3.002],[51,52,53,114.599,4.967],[52,53,54,110.548,3.283],[52,53,55,110.336,3.428],[55,53,54,109.987,3.687],[53,55,56,114.197,6.755],[55,56,57,112.441,3.563],[56,57,58,113.708,4.033],[57,58,59,112.785,2.925],[57,58,60,107.673,6.332],[60,58,59,108.894,3.641],[58,60,61,116.705,6.695],[60,61,62,114.927,7.262],[61,62,63,113.159,5.527],[62,63,64,104.868,4.9],[62,63,65,114.4,4.557],[65,63,64,110.234,4.281]],"t":[[17,19,29,36,-5,18,2],[20,22,31,38,60,17,3],[13,25,34,41,60,20,2],[25,34,41,43,180,5,1],[5,14,26,35,60,10,3],[14,26,35,42,60,16,3],[26,35,42,45,30,21,6],[35,42,45,46,180,6,1],[45,46,47,48,30,25,6],[46,47,48,50,180,8,1],[47,48,50,51,30,25,6],[48,50,51,52,60,9,3],[50,51,52,53,60,15,3],[51,52,53,55,60,15,3],[52,53,55,56,60,15,3],[53,55,56,57,60,15,3],[55,56,57,58,60,15,3],[56,57,58,60,60,15,3],[57,58,60,61,60,15,3],[58,60,61,62,60,15,3],[60,61,62,63,60,15,3],[61,62,63,65,60,15,3]],"c":[[14,5,26,16,-2.7004861246837173],[16,27,14,6,-2.7534987430189783],[25,34,33,13,-2.6218505765866564],[20,9,22,30,-2.6215252049839552],[22,31,10,20,-2.689781662807066],[53,54,52,55,-2.703408162728532],[58,59,57,60,-2.7433839333133734],[63,64,62,65,-2.710532141802359]],"p":[[[42,35,44,45,46],0.03],[[46,47,48,49,50],0.015],[[13,5,1,6,15],0.032],[[15,7,17,19,8,2,18],0.03],[[18,9,3,10,21],0.031],[[21,11,23,24,12,4,13],0.022],[[17,7,28,19],0.011],[[19,17,29,8],0.016],[[23,11,32,24],0.01],[[33,39,25,24],0.005],[[29,19,36,37],0.009],[[34,40,41,25],0.008]]},"CLA":{"g":"ligand","a":["MG","CHA","CHB","CHC","CHD","NA","C1A","C2A","C3A","C4A","CMA","CAA","CBA","CGA","O1A","O2A","NB","C1B","C2B","C3B","C4B","CMB","CAB","CBB","NC","C1C","C2C","C3C","C4C","CMC","CAC","CBC","ND","C1D","C2D","C3D","C4D","CMD","CAD","OBD","CBD","CGD","O1D","O2D","CED","C1","C2","C3","C4","C5","C6","C7","C8","C9","C10","C11","C12","C13","C14","C15","C16","C17","C18","C19","C20"],"e":["MG","C","C","C","C","N","C","C","C","C","C","C","C","C","O","O","N","C","C","C","C","C","C","C","N","C","C","C","C","C","C","C","N","C","C","C","C","C","C","O","C","C","O","O","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C"],"b":[[15,45,1.442,0.02],[5,9,1.37,0.02],[35,38,1.454,0.02],[26,29,1.464,0.02],[35,36,1.477,0.02],[47,48,1.482,0.02],[57,58,1.515,0.02],[1,6,1.367,0.02],[1,40,1.512,0.02],[16,20,1.415,0.02],[38,40,1.563,0.02],[0,16,2.013,0.02],[41,43,1.363,0.02],[40,41,1.505,0.02],[51,52,1.524,0.02],[62,63,1.515,0.02],[61,62,1.523,0.02],[8,9,1.532,0.02],[41,42,1.235,0.02],[26,27,1.396,0.02],[43,44,1.429,0.02],[24,28,1.398,0.02],[19,20,1.491,0.02],[1,36,1.432,0.02],[49,50,1.517,0.02],[8,10,1.508,0.02],[59,60,1.515,0.02],[25,26,1.459,0.02],[56,57,1.523,0.02],[27,28,1.46,0.02],[11,12,1.515,0.02],[30,31,1.511,0.02],[18,21,1.462,0.02],[13,14,1.233,0.02],[60,61,1.514,0.02],[2,9,1.384,0.02],[4,28,1.408,0.02],[62,64,1.514,0.02],[0,24,2.088,0.02],[7,11,1.518,0.02],[17,18,1.492,0.02],[19,22,1.439,0.02],[55,56,1.515,0.02],[7,8,1.549,0.02],[3,25,1.427,0.02],[4,33,1.381,0.02],[6,7,1.526,0.02],[18,19,1.377,0.02],[12,13,1.498,0.02],[50,51,1.515,0.02],[0,32,2.022,0.02],[52,53,1.515,0.02],[22,23,1.335,0.02],[0,5,2.089,0.02],[32,33,1.421,0.02],[46,47,1.343,0.02],[16,17,1.359,0.02],[27,30,1.472,0.02],[47,49,1.49,0.02],[54,55,1.513,0.02],[13,15,1.367,0.02],[34,37,1.462,0.02],[32,36,1.333,0.02],[45,46,1.484,0.02],[3,20,1.363,0.02],[34,35,1.385,0.02],[5,6,1.401,0.02],[57,59,1.525,0.02],[33,34,1.483,0.02],[2,17,1.408,0.02],[52,54,1.524,0.02],[38,39,1.227,0.02],[24,25,1.37,0.02]],"n":[[57,56,55,111.33,3],[29,26,25,124.86,3],[58,57,56,110.89,3],[20,16,17,108.39,3],[24,0,5,175.73,3],[9,8,7,103.38,3],[16,20,3,126.1,3],[5,9,2,127.66,3],[26,25,24,109.87,3],[10,8,7,112.13,3],[41,40,1,111.76,3],[16,0,5,91.79,3],[8,9,2,120.43,3],[32,0,16,176.9,3],[36,32,0,120.78,3],[32,33,4,122.45,3],[34,33,32,108.87,3],[20,16,0,125.83,3],[36,1,6,121.8,3],[27,28,4,125.29,3],[17,16,0,125.77,3],[21,18,19,129.86,3],[25,24,0,124.4,3],[5,6,1,123.05,3],[11,7,6,110.32,3],[38,35,34,146.32,3],[27,26,25,106.65,3],[40,38,39,123.48,3],[31,30,27,112.47,3],[19,20,16,107.86,3],[59,57,56,111.44,3],[15,13,14,118.44,3],[22,19,18,130.02,3],[24,28,4,125.84,3],[55,54,52,111.58,3],[37,34,35,129.13,3],[30,27,28,126.16,3],[39,38,35,129.33,3],[6,5,0,127.73,3],[32,36,1,135.5,3],[35,34,33,106.25,3],[16,17,2,126.41,3],[23,22,19,124.73,3],[10,8,9,112.13,3],[48,47,46,122,3],[62,61,60,111.77,3],[36,32,33,106.79,3],[20,19,18,107.18,3],[33,32,0,132.32,3],[47,46,45,122.64,3],[19,20,3,126.04,3],[8,7,6,103.25,3],[54,52,53,110.21,3],[40,1,6,131.7,3],[8,9,5,111.91,3],[35,36,32,111.92,3],[28,27,26,106.81,3],[44,43,41,117.79,3],[43,41,40,113.93,3],[17,2,9,125.49,3],[24,0,16,91.3,3],[24,25,3,126.08,3],[28,24,25,107.79,3],[35,36,1,112.48,3],[30,27,26,127.02,3],[32,0,5,90.74,3],[52,51,50,111.99,3],[36,35,34,106.16,3],[25,3,20,126.17,3],[50,49,47,112.6,3],[29,26,27,128.48,3],[9,5,6,109.51,3],[64,62,61,110.54,3],[12,11,7,111.52,3],[22,19,20,122.79,3],[14,13,12,128.67,3],[27,28,24,108.87,3],[13,12,11,110.07,3],[37,34,33,124.61,3],[63,62,61,111.05,3],[32,0,24,86.27,3],[56,55,54,111.8,3],[38,35,36,107.43,3],[46,45,15,106.82,3],[43,41,42,118.28,3],[64,62,63,110.17,3],[19,18,17,106.85,3],[21,18,17,123.28,3],[59,57,58,110.31,3],[26,25,3,124.03,3],[33,4,28,125.3,3],[9,5,0,122.75,3],[15,13,12,112.89,3],[18,17,16,109.7,3],[60,59,57,111.19,3],[18,17,2,123.88,3],[49,47,46,120.95,3],[40,38,35,107.1,3],[41,40,38,112.06,3],[61,60,59,111.67,3],[49,47,48,117.04,3],[38,40,1,106.35,3],[45,15,13,116.42,3],[11,7,8,112.02,3],[34,33,4,128.63,3],[7,6,5,111.16,3],[53,52,51,110.55,3],[51,50,49,110.82,3],[7,6,1,125.78,3],[28,24,0,127.77,3],[42,41,40,127.77,3],[54,52,51,110.91,3],[40,1,36,106.43,3]],"t":[[23,22,19,18,180,30,2],[31,30,27,26,-76.84,30,2],[13,12,11,7,179.2,30,3],[14,13,12,11,-53.14,30,3],[46,45,15,13,-175.61,30,3],[47,46,45,15,179.22,30,3],[50,49,47,46,-122.12,30,3],[51,50,49,47,167.7,30,3],[52,51,50,49,168.64,30,3],[56,55,54,52,172.14,30,3],[57,56,55,54,178.11,30,3],[61,60,59,57,-171.06,30,3],[62,61,60,59,-168.05,30,3],[63,62,61,60,82.74,30,3]],"c":[[7,6,8,11,2.840400906046562],[8,7,9,10,-2.7649115962162334],[40,1,38,41,2.670781760784156],[52,51,53,54,2.5940730762344866],[57,56,58,59,2.5575084615804693]],"p":[[[0,5,16,24,32],0.02],[[41,42,43,40],0.02],[[13,14,15,12],0.02],[[45,46,47,48,49],0.02],[[39,38,40,35],0.02],[[1,36,35,6,40,32],0.02],[[35,34,37,33,36,38],0.02],[[33,4,28,32,34],0.02],[[28,24,4,27,0,25],0.02],[[27,26,30,29,25,28],0.02],[[25,3,20,26,24],0.02],[[20,19,18,3,22,16],0.02],[[18,17,16,2,19,21],0.02],[[2,9,17,5,8],0.02],[[5,6,7,1,9,0],0.02]]},"SIA":{"g":"D-saccharide","a":["C1","C2","C3","C4","C5","C6","C7","C8","C9","C11","N5","O1A","O1B","O2","O4","O6","O7","O8","O9","O10","C10"],"e":["C","C","C","C","C","C","C","C","C","C","N","O","O","O","O","O","O","O","O","O","C"],"b":[[0,1,1.585,0.02],[0,11,1.262,0.02],[0,12,1.253,0.02],[1,2,1.53,0.02],[1,13,1.379,0.02],[1,15,1.467,0.02],[2,3,1.527,0.02],[3,4,1.532,0.02],[3,14,1.439,0.02],[4,5,1.554,0.02],[4,10,1.462,0.02],[5,6,1.548,0.02],[5,15,1.423,0.02],[6,7,1.546,0.02],[6,16,1.423,0.02],[7,8,1.525,0.02],[7,17,1.428,0.02],[8,18,1.428,0.02],[20,9,1.528,0.02],[20,10,1.358,0.02],[20,19,1.229,0.02]],"n":[[12,0,11,129.76,3],[12,0,1,117.93,3],[11,0,1,112.3,3],[15,1,13,106.51,3],[15,1,2,106.86,3],[13,1,2,110.59,3],[15,1,0,109,3],[13,1,0,108.04,3],[2,1,0,115.48,3],[3,2,1,112.81,3],[14,3,4,106.87,3],[14,3,2,111.75,3],[4,3,2,111.24,3],[10,4,5,108.66,3],[10,4,3,109.46,3],[5,4,3,113.05,3],[15,5,6,103.71,3],[15,5,4,113.32,3],[6,5,4,110.56,3],[16,6,7,111.92,3],[16,6,5,109.47,3],[7,6,5,111.59,3],[17,7,8,111.9,3],[17,7,6,110.06,3],[8,7,6,111.05,3],[18,8,7,109.54,3],[20,10,4,125.68,3],[5,15,1,117.97,3],[19,20,10,124.36,3],[19,20,9,120.9,3],[10,20,9,114.74,3]],"t":[[4,3,2,1,53.91,30,1],[4,5,15,1,-50.8,30,1],[5,15,1,2,57.64,30,1],[5,4,3,2,-43.97,30,1],[15,1,2,3,-57.84,30,1],[15,5,4,3,41.81,30,1],[3,2,1,0,63.57,30,1],[5,15,1,0,-67.79,30,1],[14,3,2,1,173.27,30,1],[6,5,15,1,-170.72,30,1],[10,4,3,2,-165.25,30,1],[13,1,2,3,-173.37,30,1],[6,5,4,3,157.75,30,1],[14,3,4,5,-166.2,30,1],[13,1,15,5,175.87,30,1],[15,5,4,10,163.54,30,1],[11,0,1,2,130.45,30,3],[12,0,1,2,-50.57,30,3],[20,10,4,3,-125.44,30,3],[7,6,5,4,155.26,30,3],[16,6,5,4,-80.28,30,3],[20,10,4,5,110.66,30,3],[10,4,5,6,-80.52,30,1],[15,5,6,7,-82.95,30,1],[14,3,4,10,72.52,30,1],[15,1,0,11,-109.3,30,2],[15,1,0,12,69.68,30,2],[16,6,5,15,41.51,30,3],[8,7,6,5,168.01,30,3],[17,7,6,5,-67.51,30,3],[13,1,0,11,6.05,30,2],[13,1,0,12,-174.97,30,2],[18,8,7,6,-176.91,30,3],[16,6,7,8,44.94,30,1],[17,7,6,16,169.42,30,3],[18,8,7,17,59.66,30,3]],"c":[[1,2,13,15,-2.502065788574681],[3,14,4,2,2.5399993776094716],[4,10,5,3,-2.581007662808843],[5,15,6,4,-2.6468889951867625],[6,16,5,7,-2.4618357516764946],[7,17,6,8,-2.4331689310633138]],"p":[[[4,9,10,19,20],0.02],[[0,1,11,12],0.02]]},"NDG":{"g":"D-saccharide","a":["C1","C2","C3","C4","C5","C6","C7","C8","O5","O3","O4","O6","O7","N2","O1"],"e":["C","C","C","C","C","C","C","C","O","O","O","O","O","N","O"],"b":[[0,1,1.526,0.02],[0,8,1.392,0.02],[0,14,1.407,0.02],[1,2,1.537,0.02],[1,13,1.44,0.02],[2,3,1.546,0.02],[2,9,1.408,0.02],[3,4,1.529,0.02],[3,10,1.408,0.02],[4,5,1.526,0.02],[4,8,1.429,0.02],[5,11,1.407,0.02],[6,7,1.509,0.02],[6,12,1.222,0.02],[6,13,1.349,0.02]],"n":[[14,0,8,112.5,3],[14,0,1,107.62,3],[8,0,1,112.04,3],[13,1,2,111.62,3],[13,1,0,111.12,3],[2,1,0,112.15,3],[9,2,3,112.69,3],[9,2,1,106.07,3],[3,2,1,112.17,3],[10,3,4,112.1,3],[10,3,2,111.9,3],[4,3,2,111.81,3],[8,4,5,110.16,3],[8,4,3,113.2,3],[5,4,3,112.41,3],[11,5,4,112.69,3],[13,6,12,123.36,3],[13,6,7,114.97,3],[12,6,7,121.67,3],[4,8,0,119.1,3],[6,13,1,124.47,3]],"t":[[3,2,1,0,-20.77,30,1],[3,4,8,0,-17.47,30,1],[4,8,0,1,-37.75,30,1],[4,3,2,1,-31.22,30,1],[8,0,1,2,57.83,30,1],[8,4,3,2,53.31,30,1],[9,2,1,0,-144.2,30,1],[5,4,8,0,109.34,30,1],[10,3,2,1,95.47,30,1],[14,0,1,2,-66.36,30,1],[5,4,3,2,-72.31,30,1],[13,1,2,3,-146.2,30,1],[9,2,3,4,88.41,30,1],[14,0,8,4,83.67,30,1],[13,1,0,8,-176.47,30,1],[10,3,4,8,-73.28,30,1],[6,13,1,0,110.24,30,3],[6,13,1,2,-123.76,30,3],[11,5,4,3,-174.66,30,3],[10,3,4,5,161.11,30,1],[11,5,4,8,58.08,30,3],[13,1,2,9,90.37,30,1],[10,3,2,9,-144.89,30,1],[14,0,1,13,59.34,30,1]],"c":[[0,1,8,14,2.184378853946191],[1,13,2,0,2.3694051553042943],[2,9,1,3,2.4848191760142466],[3,10,4,2,2.298752866904007],[4,8,3,5,-2.303205853066083]],"p":[[[1,6,7,12,13],0.02]]},"FUL":{"g":"L-saccharide","a":["C1","C2","O2","C3","O3","C4","O4","C5","C6","O5","O1"],"e":["C","C","O","C","O","C","O","C","C","O","O"],"b":[[0,1,1.534,0.02],[0,9,1.392,0.02],[0,10,1.388,0.02],[1,2,1.409,0.02],[1,3,1.523,0.02],[3,4,1.403,0.02],[3,5,1.531,0.02],[5,6,1.406,0.02],[5,7,1.532,0.02],[7,8,1.515,0.02],[7,9,1.417,0.02]],"n":[[10,0,9,104.96,3],[10,0,1,112.11,3],[9,0,1,111.3,3],[3,1,2,113.21,3],[3,1,0,109.17,3],[2,1,0,110.25,3],[5,3,4,113.31,3],[5,3,1,110.04,3],[4,3,1,108.59,3],[7,5,6,112.42,3],[7,5,3,109.01,3],[6,5,3,108.45,3],[9,7,8,107.88,3],[9,7,5,110.38,3],[8,7,5,113.24,3],[7,9,0,113.1,3]],"t":[[5,3,1,0,53.42,30,1],[5,7,9,0,-61.78,30,1],[7,9,0,1,61.43,30,1],[7,5,3,1,-54.2,30,1],[9,0,1,3,-56.35,30,1],[9,7,5,3,56.95,30,1],[4,3,1,0,177.97,30,1],[8,7,9,0,174.01,30,1],[6,5,3,1,68.5,30,1],[9,0,1,2,178.68,30,1],[5,3,1,2,176.65,30,1],[10,0,1,3,-173.57,30,1],[8,7,5,3,178.03,30,1],[7,5,3,4,-175.98,30,1],[9,7,5,6,-63.33,30,1],[10,0,9,7,-177.08,30,1],[10,0,1,2,61.46,30,1],[4,3,1,2,-58.81,30,1],[6,5,3,4,-53.28,30,1],[8,7,5,6,57.74,30,1]],"c":[[0,1,9,10,2.2749343172022476],[1,2,0,3,2.390765638500924],[3,4,1,5,-2.3993039016008195],[5,6,7,3,2.4889826492721454],[7,9,5,8,2.426584865930289]],"p":[]},"XYP":{"g":"D-saccharide","a":["O1","C1","C2","C3","C4","C5","O2","O3","O4","O5"],"e":["O","C","C","C","C","C","O","O","O","O"],"b":[[0,1,1.377,0.02],[1,2,1.526,0.02],[1,9,1.409,0.02],[2,3,1.526,0.02],[2,6,1.403,0.02],[3,4,1.521,0.02],[3,7,1.408,0.02],[4,5,1.527,0.02],[4,8,1.408,0.02],[5,9,1.409,0.02]],"n":[[9,1,2,109.74,3],[9,1,0,108.39,3],[2,1,0,109.01,3],[6,2,3,111.58,3],[6,2,1,108.22,3],[3,2,1,109.27,3],[7,3,4,112.92,3],[7,3,2,107.15,3],[4,3,2,110.13,3],[8,4,5,111.56,3],[8,4,3,107.92,3],[5,4,3,108.57,3],[9,5,4,110.66,3],[5,9,1,112.78,3]],"t":[[4,5,9,1,62.88,30,1],[4,3,2,1,-54.7,30,1],[5,9,1,2,-62.55,30,1],[5,4,3,2,54.11,30,1],[9,1,2,3,57.39,30,1],[9,5,4,3,-57.2,30,1],[3,2,1,0,175.96,30,1],[5,9,1,0,178.51,30,1],[7,3,2,1,-177.88,30,1],[8,4,3,2,175.18,30,1],[6,2,3,4,-174.34,30,1],[7,3,4,5,173.85,30,1],[9,1,2,6,179.09,30,1],[9,5,4,8,-176,30,1],[6,2,1,0,-62.34,30,1],[7,3,2,6,62.47,30,1],[8,4,3,7,-65.07,30,1]],"c":[[1,0,2,9,-2.314063968494583],[2,6,1,3,-2.49277219218228],[3,7,2,4,2.454069082727169],[4,8,3,5,-2.526418289126672]],"p":[]},"RAM":{"g":"L-saccharide","a":["C1","C2","C3","C4","C5","C6","O1","O2","O3","O4","O5"],"e":["C","C","C","C","C","C","O","O","O","O","O"],"b":[[0,1,1.53,0.02],[0,6,1.394,0.02],[0,10,1.401,0.02],[1,2,1.523,0.02],[1,7,1.404,0.02],[2,3,1.541,0.02],[2,8,1.406,0.02],[3,4,1.542,0.02],[3,9,1.409,0.02],[4,5,1.514,0.02],[4,10,1.417,0.02]],"n":[[10,0,6,112.2,3],[10,0,1,111.55,3],[6,0,1,107.48,3],[7,1,2,113.89,3],[7,1,0,107.23,3],[2,1,0,110.01,3],[8,2,3,112.76,3],[8,2,1,108.19,3],[3,2,1,108.92,3],[9,3,4,111.27,3],[9,3,2,107.59,3],[4,3,2,110.75,3],[10,4,5,107.95,3],[10,4,3,109.56,3],[5,4,3,112.68,3],[4,10,0,114.82,3]],"t":[[3,2,1,0,-62.56,30,1],[3,4,10,0,-68.73,30,1],[4,10,0,1,33.95,30,1],[4,3,2,1,29.02,30,1],[10,0,1,2,31.73,30,1],[10,4,3,2,31.87,30,1],[8,2,1,0,60.34,30,1],[5,4,10,0,168.23,30,1],[9,3,2,1,-92.8,30,1],[6,0,1,2,155.11,30,1],[5,4,3,2,152.06,30,1],[7,1,2,3,177.03,30,1],[8,2,3,4,-91.09,30,1],[6,0,10,4,-86.71,30,1],[10,0,1,7,156.08,30,1],[10,4,3,9,151.49,30,1],[9,3,4,5,-88.32,30,1],[7,1,0,6,-80.54,30,1],[8,2,1,7,-60.07,30,1],[9,3,2,8,147.1,30,1]],"c":[[0,1,6,10,2.213437101517602],[1,7,0,2,-2.4242086085651064],[2,8,1,3,-2.490040209618314],[3,9,4,2,-2.536330729194532],[4,10,3,5,2.485909676737286]],"p":[]},"FRU":{"g":"D-saccharide","a":["C1","C2","C3","C4","C5","C6","O1","O2","O3","O4","O5","O6"],"e":["C","C","C","C","C","C","O","O","O","O","O","O"],"b":[[0,1,1.524,0.02],[0,6,1.405,0.02],[1,2,1.541,0.02],[1,7,1.388,0.02],[1,10,1.412,0.02],[2,3,1.519,0.02],[2,8,1.398,0.02],[3,4,1.528,0.02],[3,9,1.401,0.02],[4,5,1.509,0.02],[4,10,1.42,0.02],[5,11,1.407,0.02]],"n":[[6,0,1,109,3],[10,1,7,110.56,3],[10,1,2,104.71,3],[7,1,2,113.59,3],[10,1,0,109.29,3],[7,1,0,105.36,3],[2,1,0,113.36,3],[8,2,3,115.89,3],[8,2,1,110.49,3],[3,2,1,102.76,3],[9,3,4,115,3],[9,3,2,110.62,3],[4,3,2,100.7,3],[10,4,5,110.49,3],[10,4,3,104.97,3],[5,4,3,113.47,3],[11,5,4,109.35,3],[4,10,1,112,3]],"t":[[4,3,2,1,37.22,30,1],[3,4,10,1,18.32,30,1],[4,10,1,2,5.89,30,1],[10,4,3,2,-34.5,30,1],[10,1,2,3,-27.68,30,1],[3,2,1,0,-146.72,30,1],[4,10,1,0,127.64,30,1],[9,3,2,1,159.27,30,1],[5,4,10,1,141.01,30,1],[5,4,3,2,-155.24,30,1],[7,1,2,3,93.04,30,1],[8,2,3,4,157.81,30,1],[7,1,10,4,-116.82,30,1],[10,1,2,8,-151.91,30,1],[10,4,3,9,-153.43,30,1],[8,2,1,0,89.04,30,1],[6,0,1,2,62.44,30,3],[11,5,4,3,-176.27,30,3],[9,3,4,5,85.83,30,1],[10,1,0,6,-53.94,30,3],[8,2,1,7,-31.19,30,1],[9,3,2,8,-80.14,30,1],[11,5,4,10,66.16,30,3],[7,1,0,6,-172.76,30,3]],"c":[[1,2,7,10,2.301381429293242],[2,8,3,1,-2.471722100412008],[3,9,4,2,2.5347772054857427],[4,10,3,5,-2.4937506453475295]],"p":[]},"IPA":{"g":"ligand","a":["C1","C2","C3","O2"],"e":["C","C","C","O"],"b":[[0,1,1.517,0.02],[1,2,1.522,0.02],[1,3,1.417,0.02]],"n":[[3,1,2,111.56,3],[3,1,0,107.34,3],[2,1,0,111.59,3]],"t":[],"c":[],"p":[]},"EOH":{"g":"ligand","a":["C1","C2","O"],"e":["C","C","O"],"b":[[0,1,1.513,0.02],[0,2,1.413,0.02]],"n":[[2,0,1,108.98,3]],"t":[],"c":[],"p":[]},"MOH":{"g":"ligand","a":["C","O"],"e":["C","O"],"b":[[0,1,1.408,0.02]],"n":[],"t":[],"c":[],"p":[]},"DTT":{"g":"ligand","a":["S1","C1","C2","O2","C3","O3","C4","S4"],"e":["S","C","C","O","C","O","C","S"],"b":[[0,1,1.828,0.02],[1,2,1.516,0.02],[2,3,1.407,0.02],[2,4,1.533,0.02],[4,5,1.415,0.02],[4,6,1.53,0.02],[6,7,1.829,0.02]],"n":[[2,1,0,108.5,3],[4,2,3,110.2,3],[4,2,1,113.81,3],[3,2,1,106.76,3],[6,4,5,109.53,3],[6,4,2,114.03,3],[5,4,2,104.38,3],[7,6,4,114.21,3]],"t":[[3,2,1,0,-51.73,30,3],[4,2,1,0,-173.54,30,3],[5,4,2,1,178.6,30,3],[6,4,2,1,-61.92,30,3],[7,6,4,2,81.07,30,3],[5,4,2,3,58.71,30,3],[6,4,2,3,178.19,30,3],[7,6,4,5,-162.4,30,3]],"c":[[2,1,3,4,2.434364447754187],[4,5,2,6,2.5560099619276695]],"p":[]},"BOG":{"g":"D-saccharide","a":["C1","O1","C2","O2","C3","O3","C4","O4","C5","O5","C6","O6","C1'","C2'","C3'","C4'","C5'","C6'","C7'","C8'"],"e":["C","O","C","O","C","O","C","O","C","O","C","O","C","C","C","C","C","C","C","C"],"b":[[0,1,1.372,0.02],[0,2,1.524,0.02],[0,9,1.41,0.02],[1,12,1.423,0.02],[2,3,1.403,0.02],[2,4,1.523,0.02],[4,5,1.408,0.02],[4,6,1.524,0.02],[6,7,1.405,0.02],[6,8,1.535,0.02],[8,9,1.41,0.02],[8,10,1.522,0.02],[10,11,1.415,0.02],[12,13,1.518,0.02],[13,14,1.524,0.02],[14,15,1.523,0.02],[15,16,1.523,0.02],[16,17,1.523,0.02],[17,18,1.524,0.02],[18,19,1.522,0.02]],"n":[[9,0,2,109.37,3],[9,0,1,108.04,3],[2,0,1,109.4,3],[12,1,0,116.52,3],[4,2,3,111.69,3],[4,2,0,108.33,3],[3,2,0,108.61,3],[6,4,5,112.42,3],[6,4,2,110.88,3],[5,4,2,107.25,3],[8,6,7,112.75,3],[8,6,4,109.15,3],[7,6,4,107.3,3],[10,8,9,105.61,3],[10,8,6,113.05,3],[9,8,6,109.7,3],[8,9,0,113.95,3],[11,10,8,108.59,3],[13,12,1,111.88,3],[14,13,12,114.49,3],[15,14,13,113.14,3],[16,15,14,112.74,3],[17,16,15,113.55,3],[18,17,16,113.22,3],[19,18,17,112.98,3]],"t":[[13,12,1,0,-105.13,30,3],[14,13,12,1,67.48,30,3],[15,14,13,12,176.75,30,3],[16,15,14,13,-178.98,30,3],[17,16,15,14,-179.81,30,3],[18,17,16,15,-179.22,30,3],[19,18,17,16,-179.91,30,3],[6,4,2,0,-55.26,30,1],[6,8,9,0,62,30,1],[8,9,0,2,-63.97,30,1],[8,6,4,2,53.71,30,1],[9,0,2,4,58.29,30,1],[9,8,6,4,-54.94,30,1],[5,4,2,0,-178.34,30,1],[10,8,9,0,-175.87,30,1],[4,2,0,1,176.44,30,1],[8,9,0,1,177.03,30,1],[7,6,4,2,176.2,30,1],[9,0,2,3,179.77,30,1],[6,4,2,3,-174.82,30,1],[10,8,6,4,-172.52,30,1],[8,6,4,5,173.76,30,1],[9,8,6,7,-174.08,30,1],[3,2,0,1,-62.08,30,1],[12,1,0,2,158.99,30,3],[5,4,2,3,62.09,30,1],[7,6,4,5,-63.76,30,1],[11,10,8,6,-60.76,30,3],[10,8,6,7,68.34,30,1],[12,1,0,9,-82.02,30,3],[11,10,8,9,179.29,30,3]],"c":[[0,1,2,9,-2.3130389234081608],[2,3,0,4,-2.498089555045282],[4,5,2,6,2.4432917345056877],[6,7,8,4,2.500891678768464],[8,9,6,10,-2.5294809755622487]],"p":[]},"LDA":{"g":"ligand","a":["N1","O1","CM1","CM2","C1","C2","C3","C4","C5","C6","C7","C8","C9","C10","C11","C12"],"e":["N","O","C","C","C","C","C","C","C","C","C","C","C","C","C","C"],"b":[[0,1,1.354,0.02],[0,2,1.486,0.02],[0,3,1.486,0.02],[0,4,1.503,0.02],[4,5,1.515,0.02],[5,6,1.525,0.02],[6,7,1.523,0.02],[7,8,1.525,0.02],[8,9,1.527,0.02],[9,10,1.525,0.02],[10,11,1.524,0.02],[11,12,1.525,0.02],[12,13,1.526,0.02],[13,14,1.525,0.02],[14,15,1.522,0.02]],"n":[[4,0,3,110.4,3],[4,0,2,107.75,3],[3,0,2,108.02,3],[4,0,1,110.87,3],[3,0,1,110.03,3],[2,0,1,109.69,3],[5,4,0,114.17,3],[6,5,4,110.76,3],[7,6,5,112.52,3],[8,7,6,112.93,3],[9,8,7,114,3],[10,9,8,114.33,3],[11,10,9,113.02,3],[12,11,10,112.82,3],[13,12,11,114.61,3],[14,13,12,114.12,3],[15,14,13,112.8,3]],"t":[[6,5,4,0,176.78,30,3],[5,4,0,1,-56.33,30,3],[7,6,5,4,-178.67,30,3],[8,7,6,5,-178.01,30,3],[9,8,7,6,178.6,30,3],[10,9,8,7,70.11,30,3],[11,10,9,8,-178.46,30,3],[12,11,10,9,-177.65,30,3],[13,12,11,10,-177.13,30,3],[14,13,12,11,68.73,30,3],[15,14,13,12,176.48,30,3]],"c":[],"p":[]},"LMT":{"g":"D-saccharide","a":["C1B","C2B","C3B","C4B","C5B","C6B","O1B","O2B","O3B","O4'","O5B","O6B","C1'","C2'","C3'","C4'","C5'","C6'","O2'","O3'","O5'","O6'","C2","C3","C4","C5","C6","C7","C8","C9","C10","C11","C12","O1'","C1"],"e":["C","C","C","C","C","C","O","O","O","O","O","O","C","C","C","C","C","C","O","O","O","O","C","C","C","C","C","C","C","C","C","C","C","O","C"],"b":[[0,1,1.53,0.02],[0,6,1.395,0.02],[0,10,1.393,0.02],[1,2,1.521,0.02],[1,7,1.41,0.02],[2,3,1.524,0.02],[2,8,1.406,0.02],[3,4,1.532,0.02],[3,9,1.409,0.02],[4,5,1.512,0.02],[4,10,1.422,0.02],[5,11,1.407,0.02],[6,15,1.414,0.02],[12,13,1.523,0.02],[12,33,1.373,0.02],[12,20,1.408,0.02],[13,14,1.524,0.02],[13,18,1.404,0.02],[14,15,1.528,0.02],[14,19,1.404,0.02],[15,16,1.53,0.02],[16,17,1.514,0.02],[16,20,1.411,0.02],[17,21,1.407,0.02],[33,34,1.421,0.02],[34,22,1.516,0.02],[22,23,1.529,0.02],[23,24,1.528,0.02],[24,25,1.526,0.02],[25,26,1.527,0.02],[26,27,1.527,0.02],[27,28,1.529,0.02],[28,29,1.531,0.02],[29,30,1.526,0.02],[30,31,1.524,0.02],[31,32,1.522,0.02]],"n":[[10,0,6,111.63,3],[10,0,1,110.94,3],[6,0,1,108.79,3],[7,1,2,112.24,3],[7,1,0,107.79,3],[2,1,0,111.07,3],[8,2,3,112.12,3],[8,2,1,107.46,3],[3,2,1,109.12,3],[9,3,4,111.35,3],[9,3,2,107.58,3],[4,3,2,109.17,3],[10,4,5,107.62,3],[10,4,3,109.73,3],[5,4,3,114.23,3],[11,5,4,109.89,3],[15,6,0,117.87,3],[4,10,0,115.53,3],[20,12,33,107.93,3],[20,12,13,109.34,3],[33,12,13,109.47,3],[18,13,14,111.6,3],[18,13,12,108.35,3],[14,13,12,108.59,3],[19,14,15,112.3,3],[19,14,13,107.59,3],[15,14,13,111.18,3],[16,15,14,110.04,3],[16,15,6,109.34,3],[14,15,6,108.72,3],[20,16,17,107.59,3],[20,16,15,108.71,3],[17,16,15,112.27,3],[21,17,16,108.71,3],[16,20,12,114.46,3],[23,22,34,115.42,3],[24,23,22,117.09,3],[25,24,23,115.2,3],[26,25,24,115.09,3],[27,26,25,115.22,3],[28,27,26,117.26,3],[29,28,27,116.37,3],[30,29,28,116.03,3],[31,30,29,112.75,3],[32,31,30,112.79,3],[34,33,12,114.99,3],[22,34,33,110.21,3]],"t":[[22,34,33,12,166.65,30,3],[23,22,34,33,-76.54,30,3],[24,23,22,34,68.2,30,3],[25,24,23,22,56.91,30,3],[26,25,24,23,55.52,30,3],[27,26,25,24,55.13,30,3],[28,27,26,25,55.95,30,3],[29,28,27,26,66.41,30,3],[30,29,28,27,-84.45,30,3],[31,30,29,28,-173.75,30,3],[32,31,30,29,-179.77,30,3],[3,2,1,0,-53.73,30,1],[3,4,10,0,59.84,30,1],[4,10,0,1,-57.12,30,1],[4,3,2,1,55.94,30,1],[10,0,1,2,53.08,30,1],[10,4,3,2,-57.62,30,1],[15,14,13,12,-53.33,30,1],[15,16,20,12,62.78,30,1],[16,20,12,13,-64.86,30,1],[16,15,14,13,52.54,30,1],[20,12,13,14,57.34,30,1],[20,16,15,14,-54.54,30,1],[8,2,1,0,-175.52,30,1],[14,15,6,0,102.29,30,3],[16,15,6,0,-137.55,30,3],[5,4,10,0,-175.31,30,1],[15,6,0,1,-134.87,30,3],[9,3,2,1,176.91,30,1],[6,0,1,2,-70.08,30,1],[5,4,3,2,-178.57,30,1],[7,1,2,3,-174.48,30,1],[8,2,3,4,174.87,30,1],[6,0,10,4,64.39,30,1],[13,14,15,6,172.25,30,1],[20,16,15,6,-173.88,30,1],[10,0,1,7,176.42,30,1],[10,4,3,9,-176.27,30,1],[15,6,0,10,102.39,30,3],[19,14,13,12,-176.68,30,1],[17,16,20,12,-175.41,30,1],[33,12,13,14,175.38,30,1],[17,16,15,14,-173.45,30,1],[18,13,14,15,-172.69,30,1],[19,14,15,16,173.15,30,1],[33,12,20,16,176.14,30,1],[20,12,13,18,178.72,30,1],[11,5,4,3,57.68,30,3],[9,3,4,5,62.79,30,1],[7,1,0,6,53.26,30,1],[19,14,15,6,-67.13,30,1],[17,16,15,6,67.21,30,1],[8,2,1,7,63.73,30,1],[9,3,2,8,-64.16,30,1],[11,5,4,10,-64.43,30,3],[34,33,12,13,161.15,30,3],[21,17,16,15,-177.42,30,3],[33,12,13,18,-63.24,30,1],[19,14,13,18,63.96,30,1],[34,33,12,20,-79.93,30,3],[21,17,16,20,63.01,30,3]],"c":[[0,1,6,10,-2.200499289080534],[1,7,0,2,-2.435669420641881],[2,8,1,3,2.4967621676612577],[3,9,4,2,2.5400704663210294],[4,10,3,5,-2.42521294216489],[12,13,33,20,2.3117195191988476],[13,18,12,14,-2.502781492620285],[14,19,13,15,2.427527247084917],[15,6,16,14,2.554281730849667],[16,20,15,17,-2.5077473332268774]],"p":[]},"OLA":{"g":"ligand","a":["C1","O1","O2","C2","C3","C4","C5","C6","C7","C8","C9","C10","C11","C12","C13","C14","C15","C16","C17","C18"],"e":["C","O","O","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C"],"b":[[0,1,1.248,0.02],[0,2,1.25,0.02],[0,3,1.542,0.02],[3,4,1.52,0.02],[4,5,1.524,0.02],[5,6,1.526,0.02],[6,7,1.527,0.02],[7,8,1.526,0.02],[8,9,1.528,0.02],[9,10,1.498,0.02],[10,11,1.332,0.02],[11,12,1.497,0.02],[12,13,1.531,0.02],[13,14,1.525,0.02],[14,15,1.525,0.02],[15,16,1.527,0.02],[16,17,1.527,0.02],[17,18,1.523,0.02],[18,19,1.522,0.02]],"n":[[3,0,2,116.01,3],[3,0,1,117.8,3],[2,0,1,126.17,3],[4,3,0,116.21,3],[5,4,3,112.84,3],[6,5,4,113.17,3],[7,6,5,113.7,3],[8,7,6,115.22,3],[9,8,7,113.72,3],[10,9,8,111.38,3],[11,10,9,127.72,3],[12,11,10,127.87,3],[13,12,11,113.11,3],[14,13,12,113.93,3],[15,14,13,111.79,3],[16,15,14,115.51,3],[17,16,15,113.75,3],[18,17,16,113.4,3],[19,18,17,112.67,3]],"t":[[5,4,3,0,-173,30,3],[4,3,0,1,13.12,30,3],[6,5,4,3,178.1,30,3],[7,6,5,4,-165.96,30,3],[8,7,6,5,-63.2,30,3],[9,8,7,6,-72.56,30,3],[10,9,8,7,179.41,30,3],[11,10,9,8,-136.63,30,3],[13,12,11,10,111.51,30,3],[14,13,12,11,-76.61,30,3],[15,14,13,12,178.86,30,3],[16,15,14,13,168.08,30,3],[17,16,15,14,-63.78,30,3],[18,17,16,15,-160.24,30,3],[19,18,17,16,-175.83,30,3]],"c":[],"p":[[[0,1,2,3],0.02],[[9,10,11,12],0.02]]},"OLC":{"g":"ligand","a":["C18","C10","C9","C17","C11","C8","C24","C16","C12","C7","C15","C13","C6","C14","C5","C4","C3","C2","C21","C1","C22","O19","O23","O20","O25"],"e":["C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","O","O","O","O"],"b":[[0,3,1.523,0.02],[1,2,1.332,0.02],[1,4,1.497,0.02],[2,5,1.497,0.02],[3,7,1.524,0.02],[4,8,1.528,0.02],[5,9,1.53,0.02],[6,20,1.521,0.02],[6,24,1.406,0.02],[7,10,1.524,0.02],[8,11,1.523,0.02],[9,12,1.523,0.02],[10,13,1.523,0.02],[11,13,1.524,0.02],[12,14,1.524,0.02],[14,15,1.523,0.02],[15,16,1.524,0.02],[16,17,1.52,0.02],[17,19,1.505,0.02],[18,20,1.519,0.02],[18,23,1.427,0.02],[19,21,1.206,0.02],[19,23,1.329,0.02],[20,22,1.406,0.02]],"n":[[4,1,2,128.25,3],[5,2,1,128.18,3],[7,3,0,112.86,3],[8,4,1,111.77,3],[9,5,2,111.29,3],[24,6,20,108.73,3],[10,7,3,113.46,3],[11,8,4,113.45,3],[12,9,5,113.62,3],[13,10,7,113.06,3],[13,11,8,112.77,3],[14,12,9,112.41,3],[11,13,10,113.59,3],[15,14,12,113.78,3],[16,15,14,112.38,3],[17,16,15,112.14,3],[19,17,16,113.66,3],[23,18,20,107.69,3],[23,19,21,123.19,3],[23,19,17,111.51,3],[21,19,17,125.29,3],[22,20,18,112.18,3],[22,20,6,112.58,3],[18,20,6,109.24,3],[19,23,18,117.83,3]],"t":[[10,7,3,0,-179.61,30,3],[9,5,2,1,118.73,30,3],[11,8,4,1,177.63,30,3],[8,4,1,2,130.81,30,3],[12,9,5,2,177.16,30,3],[13,10,7,3,179.79,30,3],[13,11,8,4,-175.64,30,3],[14,12,9,5,-175.76,30,3],[11,13,10,7,-178.06,30,3],[10,13,11,8,-179.99,30,3],[15,14,12,9,-178.98,30,3],[16,15,14,12,-175.73,30,3],[17,16,15,14,-178.61,30,3],[19,17,16,15,-177.45,30,3],[21,19,17,16,5.93,30,3],[20,18,23,19,-179.63,30,1],[23,18,20,6,177.22,30,1],[18,23,19,17,-177.44,30,3],[24,6,20,18,-174.2,30,1],[21,19,23,18,1.92,30,1],[24,6,20,22,60.48,30,1],[23,18,20,22,-57.23,30,1]],"c":[[20,6,18,22,2.310547787226885]],"p":[[[1,2,4,5],0.02],[[17,19,21,23],0.02]]},"PLM":{"g":"ligand","a":["C1","O1","O2","C2","C3","C4","C5","C6","C7","C8","C9","CA","CB","CC","CD","CE","CF","CG"],"e":["C","O","O","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C"],"b":[[0,1,1.249,0.02],[0,2,1.249,0.02],[0,3,1.542,0.02],[3,4,1.522,0.02],[4,5,1.524,0.02],[5,6,1.527,0.02],[6,7,1.529,0.02],[7,8,1.525,0.02],[8,9,1.524,0.02],[9,10,1.525,0.02],[10,11,1.526,0.02],[11,12,1.524,0.02],[12,13,1.524,0.02],[13,14,1.524,0.02],[14,15,1.526,0.02],[15,16,1.525,0.02],[16,17,1.523,0.02]],"n":[[3,0,2,117.18,3],[3,0,1,116.43,3],[2,0,1,126.37,3],[4,3,0,115.72,3],[5,4,3,112.64,3],[6,5,4,114.32,3],[7,6,5,115.41,3],[8,7,6,113.91,3],[9,8,7,113.49,3],[10,9,8,112.61,3],[11,10,9,114.75,3],[12,11,10,114.54,3],[13,12,11,112.86,3],[14,13,12,112.96,3],[15,14,13,114.45,3],[16,15,14,114.5,3],[17,16,15,112.64,3]],"t":[[5,4,3,0,-177.93,30,3],[4,3,0,1,-153.28,30,3],[6,5,4,3,179.84,30,3],[7,6,5,4,64.24,30,3],[8,7,6,5,60.96,30,3],[9,8,7,6,174.95,30,3],[10,9,8,7,179.39,30,3],[11,10,9,8,176.4,30,3],[12,11,10,9,64.77,30,3],[13,12,11,10,176.28,30,3],[14,13,12,11,179.83,30,3],[15,14,13,12,-177.73,30,3],[16,15,14,13,-66.25,30,3],[17,16,15,14,-177.41,30,3]],"c":[],"p":[[[0,1,2,3],0.02]]},"PAM":{"g":"ligand","a":["C1","O1","O2","C2","C3","C4","C5","C6","C7","C8","C9","C10","C11","C12","C13","C14","C15","C16"],"e":["C","O","O","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C"],"b":[[0,1,1.25,0.02],[0,2,1.247,0.02],[0,3,1.538,0.02],[3,4,1.52,0.02],[4,5,1.524,0.02],[5,6,1.524,0.02],[6,7,1.524,0.02],[7,8,1.523,0.02],[8,9,1.531,0.02],[9,10,1.499,0.02],[10,11,1.332,0.02],[11,12,1.497,0.02],[12,13,1.53,0.02],[13,14,1.523,0.02],[14,15,1.524,0.02],[15,16,1.524,0.02],[16,17,1.523,0.02]],"n":[[3,0,2,117.96,3],[3,0,1,115.96,3],[2,0,1,126.07,3],[4,3,0,116.3,3],[5,4,3,112.54,3],[6,5,4,113.56,3],[7,6,5,112.98,3],[8,7,6,113.52,3],[9,8,7,112.63,3],[10,9,8,112.71,3],[11,10,9,126.57,3],[12,11,10,126.89,3],[13,12,11,112.68,3],[14,13,12,112.69,3],[15,14,13,113.51,3],[16,15,14,113.12,3],[17,16,15,113.15,3]],"t":[[5,4,3,0,179.5,30,3],[4,3,0,1,-172.11,30,3],[6,5,4,3,-179.88,30,3],[7,6,5,4,179.03,30,3],[8,7,6,5,178.08,30,3],[9,8,7,6,177.56,30,3],[10,9,8,7,174.7,30,3],[11,10,9,8,95.5,30,3],[13,12,11,10,111.48,30,3],[14,13,12,11,175.09,30,3],[15,14,13,12,179.11,30,3],[16,15,14,13,178.64,30,3],[17,16,15,14,179.86,30,3]],"c":[],"p":[[[0,1,2,3],0.02],[[9,10,11,12],0.02]]},"MYR":{"g":"ligand","a":["C1","O1","O2","C2","C3","C4","C5","C6","C7","C8","C9","C10","C11","C12","C13","C14"],"e":["C","O","O","C","C","C","C","C","C","C","C","C","C","C","C","C"],"b":[[0,1,1.249,0.02],[0,2,1.249,0.02],[0,3,1.544,0.02],[3,4,1.523,0.02],[4,5,1.523,0.02],[5,6,1.524,0.02],[6,7,1.523,0.02],[7,8,1.524,0.02],[8,9,1.523,0.02],[9,10,1.525,0.02],[10,11,1.526,0.02],[11,12,1.524,0.02],[12,13,1.523,0.02],[13,14,1.523,0.02],[14,15,1.522,0.02]],"n":[[3,0,2,116.59,3],[3,0,1,116.96,3],[2,0,1,126.42,3],[4,3,0,115.27,3],[5,4,3,113.23,3],[6,5,4,113.68,3],[7,6,5,113.02,3],[8,7,6,113.76,3],[9,8,7,112.95,3],[10,9,8,113.44,3],[11,10,9,113.9,3],[12,11,10,114.45,3],[13,12,11,112.88,3],[14,13,12,113.34,3],[15,14,13,112.85,3]],"t":[[5,4,3,0,-66.88,30,3],[4,3,0,1,-34.48,30,3],[6,5,4,3,179.39,30,3],[7,6,5,4,178.9,30,3],[8,7,6,5,178.93,30,3],[9,8,7,6,-178.68,30,3],[10,9,8,7,179.71,30,3],[11,10,9,8,-172.15,30,3],[12,11,10,9,-63.86,30,3],[13,12,11,10,179.97,30,3],[14,13,12,11,-179.56,30,3],[15,14,13,12,179.29,30,3]],"c":[],"p":[[[0,1,2,3],0.02]]},"STE":{"g":"ligand","a":["C1","O1","O2","C2","C3","C4","C5","C6","C7","C8","C9","C10","C11","C12","C13","C14","C15","C16","C17","C18"],"e":["C","O","O","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C"],"b":[[0,1,1.247,0.02],[0,2,1.25,0.02],[0,3,1.539,0.02],[3,4,1.52,0.02],[4,5,1.524,0.02],[5,6,1.524,0.02],[6,7,1.524,0.02],[7,8,1.524,0.02],[8,9,1.524,0.02],[9,10,1.524,0.02],[10,11,1.524,0.02],[11,12,1.524,0.02],[12,13,1.524,0.02],[13,14,1.524,0.02],[14,15,1.524,0.02],[15,16,1.524,0.02],[16,17,1.524,0.02],[17,18,1.524,0.02],[18,19,1.523,0.02]],"n":[[3,0,2,115.88,3],[3,0,1,117.99,3],[2,0,1,126.13,3],[4,3,0,116.37,3],[5,4,3,112.59,3],[6,5,4,113.51,3],[7,6,5,113.13,3],[8,7,6,113.54,3],[9,8,7,113.08,3],[10,9,8,113.49,3],[11,10,9,113.09,3],[12,11,10,113.46,3],[13,12,11,113.11,3],[14,13,12,113.44,3],[15,14,13,113.13,3],[16,15,14,113.42,3],[17,16,15,113.14,3],[18,17,16,113.47,3],[19,18,17,112.69,3]],"t":[[5,4,3,0,179.54,30,3],[4,3,0,1,3.3,30,3],[6,5,4,3,-179.65,30,3],[7,6,5,4,179.72,30,3],[8,7,6,5,-179.7,30,3],[9,8,7,6,179.7,30,3],[10,9,8,7,-179.76,30,3],[11,10,9,8,179.72,30,3],[12,11,10,9,-179.87,30,3],[13,12,11,10,179.82,30,3],[14,13,12,11,-179.88,30,3],[15,14,13,12,179.97,30,3],[16,15,14,13,179.94,30,3],[17,16,15,14,179.98,30,3],[18,17,16,15,179.88,30,3],[19,18,17,16,-179.96,30,3]],"c":[],"p":[[[0,1,2,3],0.02]]},"1PE":{"g":"ligand","a":["OH2","C12","C22","OH3","C13","C23","OH4","C14","C24","OH5","C15","C25","OH6","C16","C26","OH7"],"e":["O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O"],"b":[[0,1,1.409,0.02],[1,2,1.507,0.02],[2,3,1.405,0.02],[3,5,1.404,0.02],[4,5,1.507,0.02],[4,6,1.405,0.02],[6,8,1.405,0.02],[7,8,1.506,0.02],[7,9,1.405,0.02],[9,11,1.405,0.02],[10,11,1.507,0.02],[10,12,1.404,0.02],[12,14,1.405,0.02],[13,14,1.507,0.02],[13,15,1.409,0.02]],"n":[[2,1,0,109.59,3],[3,2,1,110.08,3],[5,3,2,112.56,3],[6,4,5,110,3],[4,5,3,109.9,3],[8,6,4,112.42,3],[9,7,8,110.06,3],[7,8,6,110.02,3],[11,9,7,112.38,3],[12,10,11,109.92,3],[10,11,9,110.04,3],[14,12,10,112.53,3],[15,13,14,109.57,3],[13,14,12,110.07,3]],"t":[[3,2,1,0,65.36,30,3],[4,5,3,2,179.08,30,3],[6,4,5,3,65.23,30,2],[7,8,6,4,177.68,30,3],[9,7,8,6,65.42,30,1],[10,11,9,7,178.95,30,3],[12,10,11,9,65.36,30,1],[13,14,12,10,178.39,30,3],[15,13,14,12,65.27,30,1],[5,3,2,1,178.33,30,3],[8,6,4,5,179,30,3],[11,9,7,8,178.04,30,3],[14,12,10,11,178.61,30,3]],"c":[],"p":[]},"PE4":{"g":"ligand","a":["O1","C1","C2","O2","C3","C4","O3","C5","C6","O4","C7","C8","O5","C9","C10","O6","C11","C12","O7","C13","C14","O8","C15","C16"],"e":["O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C"],"b":[[0,1,1.409,0.02],[1,2,1.507,0.02],[2,3,1.406,0.02],[3,4,1.404,0.02],[4,5,1.507,0.02],[5,6,1.405,0.02],[6,7,1.404,0.02],[7,8,1.507,0.02],[8,9,1.405,0.02],[9,10,1.404,0.02],[10,11,1.507,0.02],[11,12,1.405,0.02],[12,13,1.404,0.02],[13,14,1.507,0.02],[14,15,1.405,0.02],[15,16,1.404,0.02],[16,17,1.507,0.02],[17,18,1.405,0.02],[18,19,1.405,0.02],[19,20,1.507,0.02],[20,21,1.404,0.02],[21,22,1.409,0.02],[22,23,1.512,0.02]],"n":[[2,1,0,109.62,3],[3,2,1,110,3],[4,3,2,112.62,3],[5,4,3,109.92,3],[6,5,4,109.86,3],[7,6,5,112.66,3],[8,7,6,109.9,3],[9,8,7,109.88,3],[10,9,8,112.71,3],[11,10,9,109.77,3],[12,11,10,109.75,3],[13,12,11,112.83,3],[14,13,12,109.64,3],[15,14,13,109.72,3],[16,15,14,112.86,3],[17,16,15,109.78,3],[18,17,16,109.79,3],[19,18,17,112.74,3],[20,19,18,109.9,3],[21,20,19,109.71,3],[22,21,20,112.98,3],[23,22,21,109.23,3]],"t":[[3,2,1,0,65,30,3],[5,4,3,2,179.1,30,3],[6,5,4,3,64.35,30,3],[8,7,6,5,178.09,30,3],[9,8,7,6,64.15,30,3],[11,10,9,8,178.2,30,3],[12,11,10,9,64.06,30,3],[14,13,12,11,177.77,30,3],[15,14,13,12,65.89,30,3],[17,16,15,14,-178.24,30,3],[18,17,16,15,67.47,30,3],[20,19,18,17,-176.75,30,3],[21,20,19,18,64.67,30,3],[23,22,21,20,177.09,30,3],[4,3,2,1,177.02,30,3],[7,6,5,4,176.76,30,3],[10,9,8,7,177.16,30,3],[13,12,11,10,179.25,30,3],[16,15,14,13,-176.86,30,3],[19,18,17,16,-179.79,30,3],[22,21,20,19,176.07,30,3]],"c":[],"p":[]},"P33":{"g":"ligand","a":["O22","C21","C20","O19","C18","C17","O16","C15","C14","O13","C12","C11","O10","C9","C8","O7","C6","C5","O4","C3","C2","O1"],"e":["O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O"],"b":[[0,1,1.409,0.02],[1,2,1.507,0.02],[2,3,1.406,0.02],[3,4,1.404,0.02],[4,5,1.506,0.02],[5,6,1.405,0.02],[6,7,1.405,0.02],[7,8,1.506,0.02],[8,9,1.405,0.02],[9,10,1.405,0.02],[10,11,1.507,0.02],[11,12,1.405,0.02],[12,13,1.405,0.02],[13,14,1.506,0.02],[14,15,1.405,0.02],[15,16,1.405,0.02],[16,17,1.506,0.02],[17,18,1.404,0.02],[18,19,1.405,0.02],[19,20,1.507,0.02],[20,21,1.409,0.02]],"n":[[2,1,0,109.54,3],[3,2,1,110.08,3],[4,3,2,112.51,3],[5,4,3,109.97,3],[6,5,4,110.01,3],[7,6,5,112.4,3],[8,7,6,110.05,3],[9,8,7,110,3],[10,9,8,112.43,3],[11,10,9,110.09,3],[12,11,10,110.07,3],[13,12,11,112.4,3],[14,13,12,110.05,3],[15,14,13,110.1,3],[16,15,14,112.36,3],[17,16,15,110.05,3],[18,17,16,109.99,3],[19,18,17,112.49,3],[20,19,18,110.09,3],[21,20,19,109.55,3]],"t":[[3,2,1,0,65.52,30,3],[5,4,3,2,178.36,30,3],[6,5,4,3,64.92,30,3],[8,7,6,5,177.6,30,3],[9,8,7,6,64.82,30,3],[11,10,9,8,177.27,30,3],[12,11,10,9,64.65,30,3],[14,13,12,11,177,30,3],[15,14,13,12,64.58,30,3],[17,16,15,14,177.87,30,3],[18,17,16,15,64.88,30,3],[20,19,18,17,179.13,30,3],[21,20,19,18,65.36,30,3],[4,3,2,1,179.08,30,3],[7,6,5,4,178.1,30,3],[10,9,8,7,177.96,30,3],[13,12,11,10,176.77,30,3],[16,15,14,13,177.26,30,3],[19,18,17,16,177.94,30,3]],"c":[],"p":[]},"12P":{"g":"ligand","a":["O37","C36","C35","O34","C33","C32","O31","C30","C29","O28","C27","C26","O25","C24","C23","O22","C21","C20","O19","C18","C17","O16","C15","C14","O13","C12","C11","O10","C9","C8","O7","C6","C5","O4","C3","C2","O1"],"e":["O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O"],"b":[[0,1,1.409,0.02],[1,2,1.507,0.02],[2,3,1.405,0.02],[3,4,1.404,0.02],[4,5,1.507,0.02],[5,6,1.405,0.02],[6,7,1.404,0.02],[7,8,1.507,0.02],[8,9,1.405,0.02],[9,10,1.404,0.02],[10,11,1.507,0.02],[11,12,1.405,0.02],[12,13,1.404,0.02],[13,14,1.507,0.02],[14,15,1.405,0.02],[15,16,1.405,0.02],[16,17,1.507,0.02],[17,18,1.405,0.02],[18,19,1.404,0.02],[19,20,1.507,0.02],[20,21,1.405,0.02],[21,22,1.404,0.02],[22,23,1.507,0.02],[23,24,1.405,0.02],[24,25,1.404,0.02],[25,26,1.507,0.02],[26,27,1.405,0.02],[27,28,1.405,0.02],[28,29,1.507,0.02],[29,30,1.405,0.02],[30,31,1.404,0.02],[31,32,1.507,0.02],[32,33,1.405,0.02],[33,34,1.405,0.02],[34,35,1.507,0.02],[35,36,1.409,0.02]],"n":[[2,1,0,109.62,3],[3,2,1,110.04,3],[4,3,2,112.58,3],[5,4,3,109.96,3],[6,5,4,109.9,3],[7,6,5,112.6,3],[8,7,6,109.92,3],[9,8,7,109.92,3],[10,9,8,112.59,3],[11,10,9,109.93,3],[12,11,10,109.96,3],[13,12,11,112.53,3],[14,13,12,109.98,3],[15,14,13,110,3],[16,15,14,112.51,3],[17,16,15,109.98,3],[18,17,16,109.92,3],[19,18,17,112.61,3],[20,19,18,109.9,3],[21,20,19,109.92,3],[22,21,20,112.58,3],[23,22,21,109.95,3],[24,23,22,110,3],[25,24,23,112.5,3],[26,25,24,110.02,3],[27,26,25,109.97,3],[28,27,26,112.56,3],[29,28,27,109.93,3],[30,29,28,109.86,3],[31,30,29,112.68,3],[32,31,30,109.83,3],[33,32,31,109.93,3],[34,33,32,112.6,3],[35,34,33,110.03,3],[36,35,34,109.67,3]],"t":[[3,2,1,0,65.1,30,3],[5,4,3,2,178.96,30,3],[6,5,4,3,64.38,30,3],[8,7,6,5,177.75,30,3],[9,8,7,6,64.01,30,3],[11,10,9,8,177.27,30,3],[12,11,10,9,63.75,30,3],[14,13,12,11,176.87,30,3],[15,14,13,12,63.84,30,3],[17,16,15,14,177.51,30,3],[18,17,16,15,64.1,30,3],[20,19,18,17,177.13,30,3],[21,20,19,18,63.95,30,3],[23,22,21,20,177.02,30,3],[24,23,22,21,64.02,30,3],[26,25,24,23,177.47,30,3],[27,26,25,24,63.95,30,3],[29,28,27,26,177.8,30,3],[30,29,28,27,63.84,30,3],[32,31,30,29,176.89,30,3],[33,32,31,30,64.11,30,3],[35,34,33,32,177.31,30,3],[36,35,34,33,64.92,30,3],[4,3,2,1,177.47,30,3],[7,6,5,4,176.73,30,3],[10,9,8,7,176.3,30,3],[13,12,11,10,176.56,30,3],[16,15,14,13,176.96,30,3],[19,18,17,16,176.54,30,3],[22,21,20,19,176.83,30,3],[25,24,23,22,176.7,30,3],[28,27,26,25,176.58,30,3],[31,30,29,28,176.59,30,3],[34,33,32,31,178.39,30,3]],"c":[],"p":[]},"PG0":{"g":"ligand","a":["C5","O2","C4","C3","O1","C2","C1","OTT"],"e":["C","O","C","C","O","C","C","O"],"b":[[0,1,1.404,0.02],[1,2,1.404,0.02],[2,3,1.507,0.02],[3,4,1.404,0.02],[4,5,1.405,0.02],[5,6,1.507,0.02],[6,7,1.409,0.02]],"n":[[2,1,0,112.6,3],[3,2,1,109.8,3],[4,3,2,109.81,3],[5,4,3,112.93,3],[6,5,4,109.89,3],[7,6,5,109.56,3]],"t":[[3,2,1,0,-179.73,30,3],[4,3,2,1,65.31,30,3],[6,5,4,3,179.71,30,3],[7,6,5,4,65.98,30,3],[5,4,3,2,-176.7,30,3]],"c":[],"p":[]},"PE8":{"g":"ligand","a":["O1","C2","C3","O4","C5","C6","O7","C8","C9","O10","C11","C12","O13","C14","C15","O16","C17","C18","O19","C20","C21","O22","C23","C24","O25"],"e":["O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O"],"b":[[0,1,1.409,0.02],[1,2,1.507,0.02],[2,3,1.405,0.02],[3,4,1.405,0.02],[4,5,1.507,0.02],[5,6,1.405,0.02],[6,7,1.404,0.02],[7,8,1.507,0.02],[8,9,1.405,0.02],[9,10,1.404,0.02],[10,11,1.507,0.02],[11,12,1.405,0.02],[12,13,1.405,0.02],[13,14,1.507,0.02],[14,15,1.404,0.02],[15,16,1.405,0.02],[16,17,1.507,0.02],[17,18,1.404,0.02],[18,19,1.405,0.02],[19,20,1.507,0.02],[20,21,1.404,0.02],[21,22,1.405,0.02],[22,23,1.508,0.02],[23,24,1.409,0.02]],"n":[[2,1,0,109.65,3],[3,2,1,110.05,3],[4,3,2,112.56,3],[5,4,3,109.99,3],[6,5,4,109.85,3],[7,6,5,112.67,3],[8,7,6,109.87,3],[9,8,7,109.92,3],[10,9,8,112.57,3],[11,10,9,109.96,3],[12,11,10,110.08,3],[13,12,11,112.41,3],[14,13,12,110.08,3],[15,14,13,109.97,3],[16,15,14,112.59,3],[17,16,15,109.91,3],[18,17,16,109.88,3],[19,18,17,112.65,3],[20,19,18,109.86,3],[21,20,19,109.99,3],[22,21,20,112.56,3],[23,22,21,110.06,3],[24,23,22,109.64,3]],"t":[[3,2,1,0,64.99,30,3],[5,4,3,2,179.2,30,3],[6,5,4,3,64.58,30,3],[8,7,6,5,177.17,30,3],[9,8,7,6,63.84,30,3],[11,10,9,8,176.71,30,3],[12,11,10,9,63.9,30,3],[14,13,12,11,177,30,3],[15,14,13,12,64.03,30,3],[17,16,15,14,176.72,30,3],[18,17,16,15,63.94,30,3],[20,19,18,17,176.28,30,3],[21,20,19,18,64.5,30,3],[23,22,21,20,177.49,30,3],[24,23,22,21,65.04,30,3],[4,3,2,1,177.84,30,3],[7,6,5,4,177.53,30,3],[10,9,8,7,176.89,30,3],[13,12,11,10,177.21,30,3],[16,15,14,13,176.79,30,3],[19,18,17,16,177.54,30,3],[22,21,20,19,178.92,30,3]],"c":[],"p":[]},"2PE":{"g":"ligand","a":["O1","C2","C3","O4","C5","C6","O7","C8","C9","O10","C11","C12","O13","C14","C15","O16","C17","C18","O19","C20","C21","O22","C23","C24","O25","C26","C27","O28"],"e":["O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O"],"b":[[0,1,1.409,0.02],[1,2,1.507,0.02],[2,3,1.405,0.02],[3,4,1.404,0.02],[4,5,1.507,0.02],[5,6,1.405,0.02],[6,7,1.405,0.02],[7,8,1.506,0.02],[8,9,1.405,0.02],[9,10,1.405,0.02],[10,11,1.506,0.02],[11,12,1.405,0.02],[12,13,1.405,0.02],[13,14,1.506,0.02],[14,15,1.405,0.02],[15,16,1.405,0.02],[16,17,1.506,0.02],[17,18,1.405,0.02],[18,19,1.405,0.02],[19,20,1.506,0.02],[20,21,1.405,0.02],[21,22,1.405,0.02],[22,23,1.507,0.02],[23,24,1.404,0.02],[24,25,1.406,0.02],[25,26,1.507,0.02],[26,27,1.409,0.02]],"n":[[2,1,0,109.61,3],[3,2,1,110.04,3],[4,3,2,112.68,3],[5,4,3,109.77,3],[6,5,4,109.82,3],[7,6,5,112.6,3],[8,7,6,109.89,3],[9,8,7,110.12,3],[10,9,8,112.28,3],[11,10,9,110.16,3],[12,11,10,110.17,3],[13,12,11,112.24,3],[14,13,12,110.15,3],[15,14,13,110.07,3],[16,15,14,112.34,3],[17,16,15,110.07,3],[18,17,16,110.08,3],[19,18,17,112.32,3],[20,19,18,110.13,3],[21,20,19,110.13,3],[22,21,20,112.31,3],[23,22,21,110.12,3],[24,23,22,110.04,3],[25,24,23,112.45,3],[26,25,24,110.09,3],[27,26,25,109.55,3]],"t":[[3,2,1,0,65.49,30,3],[5,4,3,2,-179.3,30,3],[6,5,4,3,64.7,30,3],[8,7,6,5,175.99,30,3],[9,8,7,6,64.88,30,3],[11,10,9,8,176.97,30,3],[12,11,10,9,65.57,30,3],[14,13,12,11,178.38,30,3],[15,14,13,12,64.86,30,3],[17,16,15,14,177.45,30,3],[18,17,16,15,64.7,30,3],[20,19,18,17,177.05,30,3],[21,20,19,18,65.16,30,3],[23,22,21,20,178.22,30,3],[24,23,22,21,64.98,30,3],[26,25,24,23,178.73,30,3],[27,26,25,24,65.16,30,3],[4,3,2,1,177.34,30,3],[7,6,5,4,178.94,30,3],[10,9,8,7,179.03,30,3],[13,12,11,10,177.74,30,3],[16,15,14,13,176.62,30,3],[19,18,17,16,177.94,30,3],[22,21,20,19,177.48,30,3],[25,24,23,22,176.72,30,3]],"c":[],"p":[]},"15P":{"g":"ligand","a":["OXT","C1","C2","O1","C3","C4","O2","C5","C6","O3","C7","C8","O4","C9","C10","O5","C11","C12","O6","C13","C14","O7","C15","C16","O8","C17","C18","O9","C19","C20","O10","C21","C22","O11","C23","C24","O12","C25","C26","O13","C27","C28","O14","C29","C30","O15","C31","C32","O16","C33","C34","O17","C35","C36","O18","C37","C38","O19","C39","C40","O20","C41","C42","O21","C43","C44","O22","C45","C46","O23","C47","C48","O24","C49","C50","O25","C51","C52","O26","C53","C54","O27","C55","C56","O28","C57","C58","O29","C59","C60","O30","C61","C62","O31","C63","C64","O32","C65","C66","O33","C67","C68","O34","CM"],"e":["O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C"],"b":[[0,1,1.409,0.02],[1,2,1.511,0.02],[2,3,1.404,0.02],[3,4,1.403,0.02],[4,5,1.503,0.02],[5,6,1.403,0.02],[6,7,1.402,0.02],[7,8,1.506,0.02],[8,9,1.401,0.02],[9,10,1.403,0.02],[10,11,1.505,0.02],[11,12,1.402,0.02],[12,13,1.402,0.02],[13,14,1.505,0.02],[14,15,1.404,0.02],[15,16,1.403,0.02],[16,17,1.507,0.02],[17,18,1.401,0.02],[18,19,1.401,0.02],[19,20,1.508,0.02],[20,21,1.403,0.02],[21,22,1.404,0.02],[22,23,1.507,0.02],[23,24,1.405,0.02],[24,25,1.406,0.02],[25,26,1.506,0.02],[26,27,1.406,0.02],[27,28,1.408,0.02],[28,29,1.511,0.02],[29,30,1.406,0.02],[30,31,1.407,0.02],[31,32,1.516,0.02],[32,33,1.404,0.02],[33,34,1.405,0.02],[34,35,1.511,0.02],[35,36,1.41,0.02],[36,37,1.404,0.02],[37,38,1.51,0.02],[38,39,1.408,0.02],[39,40,1.404,0.02],[40,41,1.51,0.02],[41,42,1.404,0.02],[42,43,1.404,0.02],[43,44,1.504,0.02],[44,45,1.404,0.02],[45,46,1.403,0.02],[46,47,1.505,0.02],[47,48,1.402,0.02],[48,49,1.403,0.02],[49,50,1.505,0.02],[50,51,1.406,0.02],[51,52,1.404,0.02],[52,53,1.508,0.02],[53,54,1.406,0.02],[54,55,1.405,0.02],[55,56,1.509,0.02],[56,57,1.406,0.02],[57,58,1.406,0.02],[58,59,1.507,0.02],[59,60,1.405,0.02],[60,61,1.405,0.02],[61,62,1.507,0.02],[62,63,1.405,0.02],[63,64,1.404,0.02],[64,65,1.509,0.02],[65,66,1.404,0.02],[66,67,1.406,0.02],[67,68,1.509,0.02],[68,69,1.406,0.02],[69,70,1.406,0.02],[70,71,1.504,0.02],[71,72,1.405,0.02],[72,73,1.406,0.02],[73,74,1.509,0.02],[74,75,1.404,0.02],[75,76,1.405,0.02],[76,77,1.507,0.02],[77,78,1.404,0.02],[78,79,1.404,0.02],[79,80,1.509,0.02],[80,81,1.405,0.02],[81,82,1.405,0.02],[82,83,1.508,0.02],[83,84,1.403,0.02],[84,85,1.404,0.02],[85,86,1.503,0.02],[86,87,1.403,0.02],[87,88,1.403,0.02],[88,89,1.506,0.02],[89,90,1.403,0.02],[90,91,1.405,0.02],[91,92,1.508,0.02],[92,93,1.403,0.02],[93,94,1.403,0.02],[94,95,1.506,0.02],[95,96,1.405,0.02],[96,97,1.404,0.02],[97,98,1.508,0.02],[98,99,1.403,0.02],[99,100,1.404,0.02],[100,101,1.506,0.02],[101,102,1.404,0.02],[102,103,1.401,0.02]],"n":[[2,1,0,113.84,3],[3,2,1,109.97,3],[4,3,2,112.59,3],[5,4,3,109.37,3],[6,5,4,110.27,3],[7,6,5,111.41,3],[8,7,6,110.5,3],[9,8,7,109.66,3],[10,9,8,112.73,3],[11,10,9,109.47,3],[12,11,10,108.49,3],[13,12,11,113.41,3],[14,13,12,109.06,3],[15,14,13,110.17,3],[16,15,14,112.42,3],[17,16,15,109.96,3],[18,17,16,109.67,3],[19,18,17,112.75,3],[20,19,18,109.35,3],[21,20,19,109.62,3],[22,21,20,112.54,3],[23,22,21,109.85,3],[24,23,22,110.67,3],[25,24,23,112.18,3],[26,25,24,110.26,3],[27,26,25,109.01,3],[28,27,26,114.39,3],[29,28,27,109.72,3],[30,29,28,108.76,3],[31,30,29,114.63,3],[32,31,30,109.3,3],[33,32,31,110.78,3],[34,33,32,113.09,3],[35,34,33,110.22,3],[36,35,34,111.87,3],[37,36,35,115.32,3],[38,37,36,112.39,3],[39,38,37,108.18,3],[40,39,38,117.1,3],[41,40,39,115.18,3],[42,41,40,111.01,3],[43,42,41,111.94,3],[44,43,42,110.5,3],[45,44,43,109.36,3],[46,45,44,113.11,3],[47,46,45,109.14,3],[48,47,46,109.42,3],[49,48,47,112.83,3],[50,49,48,110.03,3],[51,50,49,109.38,3],[52,51,50,113.52,3],[53,52,51,109.3,3],[54,53,52,110.45,3],[55,54,53,112.47,3],[56,55,54,110.32,3],[57,56,55,111.12,3],[58,57,56,111.81,3],[59,58,57,111.05,3],[60,59,58,109.77,3],[61,60,59,112.76,3],[62,61,60,109.91,3],[63,62,61,109.79,3],[64,63,62,112.64,3],[65,64,63,110.27,3],[66,65,64,110.33,3],[67,66,65,112.77,3],[68,67,66,110.18,3],[69,68,67,110.36,3],[70,69,68,112.35,3],[71,70,69,110.67,3],[72,71,70,109.47,3],[73,72,71,113.72,3],[74,73,72,108.95,3],[75,74,73,109.28,3],[76,75,74,113.48,3],[77,76,75,109.09,3],[78,77,76,109.87,3],[79,78,77,112.55,3],[80,79,78,110.2,3],[81,80,79,110.22,3],[82,81,80,112.57,3],[83,82,81,110.39,3],[84,83,82,110.32,3],[85,84,83,112.03,3],[86,85,84,110,3],[87,86,85,110.16,3],[88,87,86,112.7,3],[89,88,87,110.08,3],[90,89,88,110.27,3],[91,90,89,112.65,3],[92,91,90,109.77,3],[93,92,91,109.41,3],[94,93,92,113.3,3],[95,94,93,109.44,3],[96,95,94,108.55,3],[97,96,95,114.13,3],[98,97,96,108.63,3],[99,98,97,108.94,3],[100,99,98,113.36,3],[101,100,99,109.43,3],[102,101,100,109.76,3],[103,102,101,112.71,3]],"t":[[3,2,1,0,-64.18,30,3],[4,3,2,1,176.1,30,3],[5,4,3,2,177.11,30,3],[6,5,4,3,-67.36,30,3],[7,6,5,4,-179.28,30,3],[8,7,6,5,179.44,30,3],[9,8,7,6,-66.69,30,3],[10,9,8,7,-172.47,30,3],[11,10,9,8,-179.93,30,3],[12,11,10,9,-61.03,30,3],[13,12,11,10,179.43,30,3],[14,13,12,11,-174.4,30,3],[15,14,13,12,-63.86,30,3],[16,15,14,13,-178.51,30,3],[17,16,15,14,176.06,30,3],[18,17,16,15,-65.03,30,3],[19,18,17,16,-176.37,30,3],[20,19,18,17,-178.7,30,3],[21,20,19,18,-61.17,30,3],[22,21,20,19,176.82,30,3],[23,22,21,20,-170.81,30,3],[24,23,22,21,-67.73,30,3],[25,24,23,22,174.92,30,3],[26,25,24,23,179.24,30,3],[27,26,25,24,-69.49,30,3],[28,27,26,25,170.7,30,3],[29,28,27,26,148.1,30,3],[30,29,28,27,-68.09,30,3],[31,30,29,28,-171.61,30,3],[32,31,30,29,174.38,30,3],[33,32,31,30,-58.79,30,3],[34,33,32,31,173.04,30,3],[35,34,33,32,-163.04,30,3],[36,35,34,33,-67.33,30,3],[37,36,35,34,138.25,30,3],[38,37,36,35,-81.23,30,3],[39,38,37,36,-62.69,30,3],[40,39,38,37,152.39,30,3],[41,40,39,38,90.42,30,3],[42,41,40,39,-71.11,30,3],[43,42,41,40,176.14,30,3],[44,43,42,41,178.42,30,3],[45,44,43,42,-66.76,30,3],[46,45,44,43,-171.57,30,3],[47,46,45,44,-177.75,30,3],[48,47,46,45,-63.7,30,3],[49,48,47,46,175.51,30,3],[50,49,48,47,178.02,30,3],[51,50,49,48,-69.99,30,3],[52,51,50,49,-172.3,30,3],[53,52,51,50,174.35,30,3],[54,53,52,51,-63.24,30,3],[55,54,53,52,-175.61,30,3],[56,55,54,53,-172.4,30,3],[57,56,55,54,-66.2,30,3],[58,57,56,55,178.44,30,3],[59,58,57,56,-177.48,30,3],[60,59,58,57,-67.71,30,3],[61,60,59,58,-176.05,30,3],[62,61,60,59,174.61,30,3],[63,62,61,60,-63.81,30,3],[64,63,62,61,-174.76,30,3],[65,64,63,62,-175.46,30,3],[66,65,64,63,-63.68,30,3],[67,66,65,64,178.96,30,3],[68,67,66,65,-174.74,30,3],[69,68,67,66,-67.75,30,3],[70,69,68,67,170.07,30,3],[71,70,69,68,175.27,30,3],[72,71,70,69,-71.48,30,3],[73,72,71,70,-178.56,30,3],[74,73,72,71,163.16,30,3],[75,74,73,72,-67.14,30,3],[76,75,74,73,175.42,30,3],[77,76,75,74,178.98,30,3],[78,77,76,75,64.6,30,3],[79,78,77,76,-167.04,30,3],[80,79,78,77,-176.34,30,3],[81,80,79,78,-62.7,30,3],[82,81,80,79,-179.81,30,3],[83,82,81,80,-172,30,3],[84,83,82,81,-64.66,30,3],[85,84,83,82,-177.66,30,3],[86,85,84,83,-173.71,30,3],[87,86,85,84,64.62,30,3],[88,87,86,85,-171.55,30,3],[89,88,87,86,-169.87,30,3],[90,89,88,87,-59.75,30,3],[91,90,89,88,-174.35,30,3],[92,91,90,89,-177.19,30,3],[93,92,91,90,-62.7,30,3],[94,93,92,91,-179.69,30,3],[95,94,93,92,-171.06,30,3],[96,95,94,93,63.87,30,3],[97,96,95,94,-177.22,30,3],[98,97,96,95,175.64,30,3],[99,98,97,96,-62.91,30,3],[100,99,98,97,170.1,30,3],[101,100,99,98,-176.96,30,3],[102,101,100,99,-67.64,30,3],[103,102,101,100,179,30,3]],"c":[],"p":[]},"PEU":{"g":"ligand","a":["CAA","OAB","CAC","CAD","OAE","CAF","CAG","OAH","CAI","CAJ","OAK","CAL","CAM","OAN","CAO","CAP","OAQ","CAR","CAS","OAT","CAU","CAV","OAW","CAX","CAY","OAZ","CBA","CBB","OBC","CCG","CCF","OCE","CCD","CCC","OCB","CCA","CBZ","OBY","CBX","CBW","OBV","CBU","CBT","OBS","CBR","CBQ","OBP","CBO","CBN","OBM","CBL","CBK","OBJ","CBI","CBH","OBG","CBF","CBE","OBD","CCH","CCI","OCJ","CCK","CCL","OCM","CCN","CCO","OCP","CCQ","CCR","OCS","CCT","CCU","OCV","CCW","CCX","OCY","CCZ","CDA","ODB","CDC","CDD","ODE"],"e":["C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O","C","C","O"],"b":[[0,1,1.404,0.02],[1,2,1.404,0.02],[2,3,1.507,0.02],[3,4,1.405,0.02],[4,5,1.404,0.02],[5,6,1.507,0.02],[6,7,1.405,0.02],[7,8,1.405,0.02],[8,9,1.507,0.02],[9,10,1.405,0.02],[10,11,1.405,0.02],[11,12,1.507,0.02],[12,13,1.405,0.02],[13,14,1.405,0.02],[14,15,1.507,0.02],[15,16,1.405,0.02],[16,17,1.404,0.02],[17,18,1.507,0.02],[18,19,1.405,0.02],[19,20,1.405,0.02],[20,21,1.506,0.02],[21,22,1.405,0.02],[22,23,1.405,0.02],[23,24,1.506,0.02],[24,25,1.405,0.02],[25,26,1.405,0.02],[26,27,1.507,0.02],[27,28,1.404,0.02],[28,29,1.405,0.02],[29,30,1.507,0.02],[30,31,1.405,0.02],[31,32,1.405,0.02],[32,33,1.507,0.02],[33,34,1.405,0.02],[34,35,1.405,0.02],[35,36,1.507,0.02],[36,37,1.404,0.02],[37,38,1.405,0.02],[38,39,1.507,0.02],[39,40,1.404,0.02],[40,41,1.405,0.02],[41,42,1.507,0.02],[42,43,1.405,0.02],[43,44,1.405,0.02],[44,45,1.507,0.02],[45,46,1.405,0.02],[46,47,1.405,0.02],[47,48,1.507,0.02],[48,49,1.405,0.02],[49,50,1.404,0.02],[50,51,1.507,0.02],[51,52,1.404,0.02],[52,53,1.404,0.02],[53,54,1.507,0.02],[54,55,1.405,0.02],[55,56,1.405,0.02],[56,57,1.507,0.02],[57,58,1.405,0.02],[58,59,1.405,0.02],[59,60,1.507,0.02],[60,61,1.405,0.02],[61,62,1.405,0.02],[62,63,1.507,0.02],[63,64,1.405,0.02],[64,65,1.405,0.02],[65,66,1.507,0.02],[66,67,1.405,0.02],[67,68,1.405,0.02],[68,69,1.507,0.02],[69,70,1.405,0.02],[70,71,1.405,0.02],[71,72,1.507,0.02],[72,73,1.405,0.02],[73,74,1.405,0.02],[74,75,1.507,0.02],[75,76,1.405,0.02],[76,77,1.405,0.02],[77,78,1.507,0.02],[78,79,1.404,0.02],[79,80,1.405,0.02],[80,81,1.507,0.02],[81,82,1.409,0.02]],"n":[[2,1,0,112.48,3],[3,2,1,109.95,3],[4,3,2,109.86,3],[5,4,3,112.71,3],[6,5,4,109.85,3],[7,6,5,109.74,3],[8,7,6,112.68,3],[9,8,7,109.83,3],[10,9,8,110.01,3],[11,10,9,112.51,3],[12,11,10,110.04,3],[13,12,11,110.04,3],[14,13,12,112.54,3],[15,14,13,109.94,3],[16,15,14,109.68,3],[17,16,15,112.78,3],[18,17,16,109.78,3],[19,18,17,109.74,3],[20,19,18,112.73,3],[21,20,19,109.73,3],[22,21,20,110.07,3],[23,22,21,112.4,3],[24,23,22,110.15,3],[25,24,23,109.85,3],[26,25,24,112.67,3],[27,26,25,109.79,3],[28,27,26,109.72,3],[29,28,27,112.84,3],[30,29,28,109.7,3],[31,30,29,110.01,3],[32,31,30,112.53,3],[33,32,31,110.02,3],[34,33,32,109.96,3],[35,34,33,112.53,3],[36,35,34,109.94,3],[37,36,35,109.81,3],[38,37,36,112.68,3],[39,38,37,109.85,3],[40,39,38,109.85,3],[41,40,39,112.7,3],[42,41,40,109.79,3],[43,42,41,109.89,3],[44,43,42,112.6,3],[45,44,43,109.88,3],[46,45,44,109.91,3],[47,46,45,112.68,3],[48,47,46,109.84,3],[49,48,47,109.53,3],[50,49,48,113.03,3],[51,50,49,109.53,3],[52,51,50,109.56,3],[53,52,51,113.05,3],[54,53,52,109.6,3],[55,54,53,109.67,3],[56,55,54,112.82,3],[57,56,55,109.71,3],[58,57,56,109.7,3],[59,58,57,112.77,3],[60,59,58,109.67,3],[61,60,59,109.7,3],[62,61,60,112.77,3],[63,62,61,109.73,3],[64,63,62,109.68,3],[65,64,63,112.88,3],[66,65,64,109.63,3],[67,66,65,109.69,3],[68,67,66,112.8,3],[69,68,67,109.66,3],[70,69,68,109.7,3],[71,70,69,112.75,3],[72,71,70,109.77,3],[73,72,71,109.66,3],[74,73,72,112.86,3],[75,74,73,109.61,3],[76,75,74,109.67,3],[77,76,75,112.86,3],[78,77,76,109.68,3],[79,78,77,109.83,3],[80,79,78,112.67,3],[81,80,79,110.01,3],[82,81,80,109.6,3]],"t":[[3,2,1,0,-179.61,30,3],[4,3,2,1,65.41,30,3],[6,5,4,3,179.66,30,3],[7,6,5,4,64.28,30,3],[9,8,7,6,175.1,30,3],[10,9,8,7,64.27,30,3],[12,11,10,9,176.4,30,3],[13,12,11,10,65.38,30,3],[15,14,13,12,-179.03,30,3],[16,15,14,13,65.37,30,3],[18,17,16,15,178.38,30,3],[19,18,17,16,63.66,30,3],[21,20,19,18,175.46,30,3],[22,21,20,19,65.75,30,3],[24,23,22,21,-179.96,30,3],[25,24,23,22,66.35,30,3],[27,26,25,24,-179.02,30,3],[28,27,26,25,64.11,30,3],[30,29,28,27,175.97,30,3],[31,30,29,28,66.14,30,3],[33,32,31,30,179.96,30,3],[34,33,32,31,66.13,30,3],[36,35,34,33,-179.78,30,3],[37,36,35,34,63.85,30,3],[39,38,37,36,177.03,30,3],[40,39,38,37,63.57,30,3],[42,41,40,39,176.31,30,3],[43,42,41,40,64.23,30,3],[45,44,43,42,177.34,30,3],[46,45,44,43,66.11,30,3],[48,47,46,45,-176.92,30,3],[49,48,47,46,66.04,30,3],[51,50,49,48,178.97,30,3],[52,51,50,49,64.52,30,3],[54,53,52,51,178.33,30,3],[55,54,53,52,67.48,30,3],[57,56,55,54,-176.9,30,3],[58,57,56,55,66.18,30,3],[60,59,58,57,179.75,30,3],[61,60,59,58,65.6,30,3],[63,62,61,60,-179.01,30,3],[64,63,62,61,65.64,30,3],[66,65,64,63,178.19,30,3],[67,66,65,64,65.25,30,3],[69,68,67,66,179.27,30,3],[70,69,68,67,66.51,30,3],[72,71,70,69,-177.7,30,3],[73,72,71,70,65.5,30,3],[75,74,73,72,179.33,30,3],[76,75,74,73,64.44,30,3],[78,77,76,75,177.59,30,3],[79,78,77,76,65.95,30,3],[81,80,79,78,179.1,30,3],[82,81,80,79,65.92,30,3],[5,4,3,2,178.13,30,3],[8,7,6,5,178.16,30,3],[11,10,9,8,179.66,30,3],[14,13,12,11,177.66,30,3],[17,16,15,14,175.87,30,3],[20,19,18,17,179.43,30,3],[23,22,21,20,-176.95,30,3],[26,25,24,23,175.34,30,3],[29,28,27,26,178.55,30,3],[32,31,30,29,-177.96,30,3],[35,34,33,32,176.4,30,3],[38,37,36,35,176.21,30,3],[41,40,39,38,177.68,30,3],[44,43,42,41,-179.71,30,3],[47,46,45,44,-179.98,30,3],[50,49,48,47,177.69,30,3],[53,52,51,50,-174.67,30,3],[56,55,54,53,-179.35,30,3],[59,58,57,56,-179.59,30,3],[62,61,60,59,179.73,30,3],[65,64,63,62,179.82,30,3],[68,67,66,65,-177.71,30,3],[71,70,69,68,-179.78,30,3],[74,73,72,71,179.23,30,3],[77,76,75,74,179.56,30,3],[80,79,78,77,-178.49,30,3]],"c":[],"p":[]},"F3S":{"g":"ligand","a":["FE1","FE3","FE4","S4","S3","S2","S1"],"e":["FE","FE","FE","S","S","S","S"],"b":[[0,3,2.233,0.02],[0,4,2.296,0.02],[0,5,2.307,0.02],[1,3,2.227,0.02],[1,5,2.3,0.02],[1,6,2.288,0.02],[2,4,2.264,0.02],[2,5,2.317,0.02],[2,6,2.258,0.02]],"n":[[5,0,4,103.61,3],[5,0,3,102.84,3],[4,0,3,112.59,3],[6,1,5,103.25,3],[6,1,3,112.54,3],[5,1,3,103.26,3],[6,2,5,103.63,3],[6,2,4,114.75,3],[5,2,4,104.31,3],[1,3,0,74.86,3],[2,4,0,72.59,3],[2,5,1,71.75,3],[2,5,0,71.42,3],[1,5,0,72.09,3],[2,6,1,73.06,3]],"t":[],"c":[[5,0,1,2,10.768549692199748]],"p":[]},"MLA":{"g":"ligand","a":["C1","O1A","O1B","C2","C3","O3A","O3B"],"e":["C","O","O","C","C","O","O"],"b":[[0,1,1.248,0.02],[0,2,1.25,0.02],[0,3,1.534,0.02],[3,4,1.538,0.02],[4,5,1.25,0.02],[4,6,1.248,0.02]],"n":[[3,0,2,115.72,3],[3,0,1,118.39,3],[2,0,1,125.89,3],[4,3,0,110.36,3],[6,4,5,125.99,3],[6,4,3,118.1,3],[5,4,3,115.9,3]],"t":[[5,4,3,0,51.34,30,3],[4,3,0,1,-114.48,30,3]],"c":[],"p":[[[0,1,2,3],0.02],[[3,4,5,6],0.02]]},"MLT":{"g":"ligand","a":["C1","O1","O2","C2","O3","C3","C4","O4","O5"],"e":["C","O","O","C","O","C","C","O","O"],"b":[[0,1,1.25,0.02],[0,2,1.244,0.02],[0,3,1.545,0.02],[3,4,1.417,0.02],[3,5,1.522,0.02],[5,6,1.54,0.02],[6,7,1.247,0.02],[6,8,1.25,0.02]],"n":[[3,0,2,118.33,3],[3,0,1,114.83,3],[2,0,1,126.69,3],[5,3,4,111.48,3],[5,3,0,114.13,3],[4,3,0,110.75,3],[6,5,3,116.2,3],[8,6,7,126.32,3],[8,6,5,116.13,3],[7,6,5,117.51,3]],"t":[[7,6,5,3,-32.79,30,3],[6,5,3,0,67.28,30,3],[4,3,0,1,176.04,30,2],[5,3,0,1,49.26,30,2],[4,3,0,2,-8.08,30,2],[5,3,0,2,-134.86,30,2],[6,5,3,4,-59.11,30,3]],"c":[[3,0,4,5,2.277523061916596]],"p":[[[0,1,2,3],0.02],[[5,6,7,8],0.02]]},"TAR":{"g":"ligand","a":["O1","O11","C1","C2","O2","C3","O3","C4","O4","O41"],"e":["O","O","C","C","O","C","O","C","O","O"],"b":[[0,2,1.253,0.02],[1,2,1.241,0.02],[2,3,1.543,0.02],[3,4,1.405,0.02],[3,5,1.525,0.02],[5,6,1.405,0.02],[5,7,1.543,0.02],[7,8,1.253,0.02],[7,9,1.241,0.02]],"n":[[3,2,1,117.7,3],[3,2,0,115,3],[1,2,0,127.3,3],[5,3,4,111.2,3],[5,3,2,110.68,3],[4,3,2,109.51,3],[7,5,6,109.45,3],[7,5,3,110.76,3],[6,5,3,111.2,3],[9,7,8,127.31,3],[9,7,5,117.73,3],[8,7,5,114.96,3]],"t":[[4,3,2,0,-1.44,30,2],[5,3,2,0,121.5,30,2],[4,3,2,1,178.25,30,2],[5,3,2,1,-58.8,30,2],[6,5,3,2,-54.41,30,3],[7,5,3,2,-176.36,30,3],[8,7,5,3,121.79,30,2],[9,7,5,3,-58.62,30,2],[6,5,3,4,67.55,30,3],[7,5,3,4,-54.39,30,3],[8,7,5,6,-1.17,30,2],[9,7,5,6,178.42,30,2]],"c":[[3,2,4,5,-2.4466619410227914],[5,6,3,7,-2.4459291927823816]],"p":[[[0,1,2,3],0.02],[[5,7,8,9],0.02]]},"SRT":{"g":"ligand","a":["O1","O11","C1","C2","O2","C3","O3","C4","O4","O41"],"e":["O","O","C","C","O","C","O","C","O","O"],"b":[[0,2,1.237,0.02],[1,2,1.257,0.02],[2,3,1.547,0.02],[3,4,1.403,0.02],[3,5,1.546,0.02],[5,6,1.406,0.02],[5,7,1.546,0.02],[7,8,1.256,0.02],[7,9,1.239,0.02]],"n":[[3,2,1,113.81,3],[3,2,0,119.25,3],[1,2,0,126.93,3],[5,3,4,111.24,3],[5,3,2,111.21,3],[4,3,2,108.47,3],[7,5,6,108.57,3],[7,5,3,110.15,3],[6,5,3,110.76,3],[9,7,8,127.03,3],[9,7,5,119.21,3],[8,7,5,113.76,3]],"t":[[4,3,2,0,168.47,30,2],[5,3,2,0,-68.9,30,2],[4,3,2,1,-11.96,30,2],[5,3,2,1,110.68,30,2],[6,5,3,2,68.62,30,3],[7,5,3,2,-171.25,30,3],[8,7,5,3,-95.14,30,2],[9,7,5,3,85.03,30,2],[6,5,3,4,-170.36,30,3],[7,5,3,4,-50.22,30,3],[8,7,5,6,26.31,30,2],[9,7,5,6,-153.52,30,2]],"c":[[3,2,4,5,-2.498560879704514],[5,6,3,7,2.551566232665387]],"p":[[[0,1,2,3],0.02],[[5,7,8,9],0.02]]},"PGA":{"g":"ligand","a":["P","O1P","O2P","O3P","O4P","C2","C1","O1","O2"],"e":["P","O","O","O","O","C","C","O","O"],"b":[[0,1,1.678,0.02],[0,2,1.528,0.02],[0,3,1.528,0.02],[0,4,1.524,0.02],[1,5,1.41,0.02],[5,6,1.54,0.02],[6,7,1.262,0.02],[6,8,1.253,0.02]],"n":[[4,0,3,114.29,3],[4,0,2,114.2,3],[3,0,2,113.38,3],[4,0,1,101.6,3],[3,0,1,106.24,3],[2,0,1,105.64,3],[5,1,0,118.53,3],[6,5,1,113.96,3],[8,6,7,126.3,3],[8,6,5,119.76,3],[7,6,5,113.94,3]],"t":[[6,5,1,0,-169.8,30,3],[7,6,5,1,-176.69,30,3],[8,6,5,1,3.67,30,3],[5,1,0,2,59.98,30,3],[5,1,0,3,-60.74,30,3],[5,1,0,4,179.45,30,3]],"c":[],"p":[[[5,6,7,8],0.02]]},"PEP":{"g":"ligand","a":["C1","O1","O2'","C2","C3","O2","P","O1P","O2P","O3P"],"e":["C","O","O","C","C","O","P","O","O","O"],"b":[[0,1,1.248,0.02],[0,2,1.245,0.02],[0,3,1.543,0.02],[3,4,1.343,0.02],[3,5,1.331,0.02],[5,6,1.756,0.02],[6,7,1.52,0.02],[6,8,1.52,0.02],[6,9,1.523,0.02]],"n":[[3,0,2,116.63,3],[3,0,1,116.85,3],[2,0,1,126.52,3],[5,3,4,126.55,3],[5,3,0,113.73,3],[4,3,0,119.72,3],[6,5,3,126.15,3],[9,6,8,114.96,3],[9,6,7,115.28,3],[8,6,7,115.6,3],[9,6,5,105.37,3],[8,6,5,99.11,3],[7,6,5,103.71,3]],"t":[[6,5,3,0,161.41,30,3],[4,3,0,1,-8.57,30,2],[5,3,0,1,171.71,30,2],[4,3,0,2,170.97,30,2],[5,3,0,2,-8.75,30,2],[7,6,5,3,-60.82,30,3],[8,6,5,3,179.87,30,3],[9,6,5,3,60.71,30,3],[6,5,3,4,-18.29,30,3]],"c":[],"p":[[[0,1,2,3],0.02],[[0,3,4,5],0.02]]},"PYR":{"g":"ligand","a":["C1","O1","O2","C2","O3","C3"],"e":["C","O","O","C","O","C"],"b":[[0,1,1.239,0.02],[0,2,1.243,0.02],[0,3,1.558,0.02],[3,4,1.21,0.02],[3,5,1.504,0.02]],"n":[[3,0,2,114.86,3],[3,0,1,115.95,3],[2,0,1,129.19,3],[5,3,4,122,3],[5,3,0,117.02,3],[4,3,0,120.98,3]],"t":[[4,3,0,1,-11.48,30,2]],"c":[],"p":[[[0,3,4,5],0.02],[[0,1,2,3],0.02]]},"LAC":{"g":"ligand","a":["C1","C2","C3","O1","O2","OXT"],"e":["C","C","C","O","O","O"],"b":[[0,1,1.545,0.02],[0,3,1.254,0.02],[0,5,1.24,0.02],[1,2,1.523,0.02],[1,4,1.409,0.02]],"n":[[5,0,3,127.44,3],[5,0,1,117.78,3],[3,0,1,114.78,3],[4,1,2,111.14,3],[4,1,0,109.34,3],[2,1,0,111.17,3]],"t":[[3,0,1,2,-121.43,30,2],[5,0,1,2,58.43,30,2],[4,1,0,3,1.65,30,2],[5,0,1,4,-178.49,30,2]],"c":[[1,0,2,4,-2.4443749429482278]],"p":[[[0,1,3,5],0.02]]},"NHE":{"g":"ligand","a":["C3'","C2'","C1'","C6'","N","C1","C2","S","O1","O2","O3","C5'","C4'"],"e":["C","C","C","C","N","C","C","S","O","O","O","C","C"],"b":[[0,1,1.525,0.02],[0,12,1.525,0.02],[1,2,1.526,0.02],[2,3,1.527,0.02],[2,4,1.457,0.02],[3,11,1.526,0.02],[4,5,1.452,0.02],[5,6,1.519,0.02],[6,7,1.8,0.02],[7,8,1.477,0.02],[7,9,1.477,0.02],[7,10,1.477,0.02],[11,12,1.524,0.02]],"n":[[12,0,1,111.41,3],[2,1,0,111.89,3],[4,2,3,111.23,3],[4,2,1,109.43,3],[3,2,1,109.99,3],[11,3,2,111.66,3],[5,4,2,113.88,3],[6,5,4,109.97,3],[7,6,5,112.93,3],[10,7,9,113.05,3],[10,7,8,113.06,3],[9,7,8,112.96,3],[10,7,6,105.32,3],[9,7,6,105.84,3],[8,7,6,105.75,3],[12,11,3,111.35,3],[11,12,0,111,3]],"t":[[3,11,12,0,-54.88,30,1],[11,12,0,1,54.61,30,1],[12,0,1,2,-55.64,30,1],[6,5,4,2,179.87,30,3],[7,6,5,4,178.75,30,3],[8,7,6,5,57.5,30,3],[3,2,1,0,55.66,30,1],[11,3,2,1,-55.83,30,1],[12,11,3,2,56.07,30,1],[4,2,1,0,178.13,30,1],[11,3,2,4,-177.23,30,1],[5,4,2,1,162.73,30,3],[5,4,2,3,-75.55,30,3]],"c":[[2,1,3,4,-2.538372308313106]],"p":[]},"SPM":{"g":"ligand","a":["N1","C2","C3","C4","N5","C6","C7","C8","C9","N10","C11","C12","C13","N14"],"e":["N","C","C","C","N","C","C","C","C","N","C","C","C","N"],"b":[[0,1,1.452,0.02],[1,2,1.527,0.02],[2,3,1.527,0.02],[3,4,1.452,0.02],[4,5,1.452,0.02],[5,6,1.527,0.02],[6,7,1.527,0.02],[7,8,1.527,0.02],[8,9,1.452,0.02],[9,10,1.452,0.02],[10,11,1.527,0.02],[11,12,1.527,0.02],[12,13,1.452,0.02]],"n":[[2,1,0,109.47,3],[3,2,1,109.47,3],[4,3,2,109.47,3],[5,4,3,109.47,3],[6,5,4,109.47,3],[7,6,5,109.47,3],[8,7,6,109.47,3],[9,8,7,109.47,3],[10,9,8,109.47,3],[11,10,9,109.47,3],[12,11,10,109.47,3],[13,12,11,109.47,3]],"t":[[3,2,1,0,174.18,30,3],[4,3,2,1,170.51,30,3],[5,4,3,2,173.79,30,3],[6,5,4,3,174.63,30,3],[7,6,5,4,170.03,30,3],[8,7,6,5,169.5,30,3],[9,8,7,6,171.13,30,3],[10,9,8,7,170.79,30,3],[11,10,9,8,171.78,30,3],[12,11,10,9,173.3,30,3],[13,12,11,10,173.4,30,3]],"c":[],"p":[]},"SPD":{"g":"ligand","a":["N1","C2","C3","C4","C5","N6","C7","C8","C9","N10"],"e":["N","C","C","C","C","N","C","C","C","N"],"b":[[0,1,1.456,0.02],[1,2,1.521,0.02],[2,3,1.523,0.02],[3,4,1.521,0.02],[4,5,1.45,0.02],[5,6,1.451,0.02],[6,7,1.52,0.02],[7,8,1.521,0.02],[8,9,1.456,0.02]],"n":[[2,1,0,110.99,3],[3,2,1,112.67,3],[4,3,2,112.56,3],[5,4,3,111.57,3],[6,5,4,112.91,3],[7,6,5,111.54,3],[8,7,6,112.33,3],[9,8,7,110.91,3]],"t":[[3,2,1,0,179.66,30,3],[4,3,2,1,179.55,30,3],[5,4,3,2,179.53,30,3],[6,5,4,3,-178.99,30,3],[7,6,5,4,178.11,30,3],[8,7,6,5,179.19,30,3],[9,8,7,6,179.45,30,3]],"c":[],"p":[]},"PUT":{"g":"ligand","a":["N2","C4","C3","C2","C1","N1"],"e":["N","C","C","C","C","N"],"b":[[0,1,1.457,0.02],[1,2,1.521,0.02],[2,3,1.523,0.02],[3,4,1.521,0.02],[4,5,1.457,0.02]],"n":[[2,1,0,111.02,3],[3,2,1,112.73,3],[4,3,2,112.74,3],[5,4,3,111,3]],"t":[[3,2,1,0,179.45,30,3],[4,3,2,1,179.49,30,3],[5,4,3,2,179.46,30,3]],"c":[],"p":[]},"DTV":{"g":"ligand","a":["S1","C1","C2","O2","C3","O3","C4","S4"],"e":["S","C","C","O","C","O","C","S"],"b":[[0,1,1.825,0.02],[1,2,1.521,0.02],[2,3,1.41,0.02],[2,4,1.537,0.02],[4,5,1.41,0.02],[4,6,1.522,0.02],[6,7,1.825,0.02]],"n":[[2,1,0,108.79,3],[4,2,3,112.06,3],[4,2,1,110.78,3],[3,2,1,111.69,3],[6,4,5,111.69,3],[6,4,2,110.79,3],[5,4,2,112.07,3],[7,6,4,108.76,3]],"t":[[3,2,1,0,51.25,30,3],[4,2,1,0,176.94,30,3],[5,4,2,1,-64.7,30,3],[6,4,2,1,169.8,30,3],[7,6,4,2,176.78,30,3],[5,4,2,3,60.77,30,3],[6,4,2,3,-64.72,30,3],[7,6,4,5,51.07,30,3]],"c":[[2,1,3,4,-2.326115358117538],[4,5,2,6,-2.326884859302874]],"p":[]},"MPO":{"g":"ligand","a":["S1","O1","O2","O4","N1","C1","O3","C2","C3","C4","C5","C6","C7"],"e":["S","O","O","O","N","C","O","C","C","C","C","C","C"],"b":[[0,1,1.477,0.02],[0,2,1.478,0.02],[0,5,1.801,0.02],[0,6,1.477,0.02],[3,10,1.411,0.02],[3,11,1.41,0.02],[4,8,1.45,0.02],[4,9,1.451,0.02],[4,12,1.452,0.02],[5,7,1.519,0.02],[7,8,1.524,0.02],[9,10,1.517,0.02],[11,12,1.517,0.02]],"n":[[6,0,5,105.38,3],[6,0,2,112.85,3],[5,0,2,105.84,3],[6,0,1,113.1,3],[5,0,1,105.88,3],[2,0,1,112.94,3],[11,3,10,110.75,3],[12,4,9,109.39,3],[12,4,8,112.75,3],[9,4,8,111.89,3],[7,5,0,113.01,3],[8,7,5,111.02,3],[7,8,4,112.92,3],[10,9,4,110.12,3],[9,10,3,111.66,3],[12,11,3,111.8,3],[11,12,4,110.29,3]],"t":[[4,9,10,3,57.62,30,1],[4,12,11,3,-56.97,30,1],[11,12,4,9,56.58,30,1],[12,11,3,10,56.64,30,1],[9,4,8,7,-163.8,30,1],[5,7,8,4,177.47,30,1],[8,7,5,0,179.21,30,3],[7,5,0,1,58.79,30,3],[11,3,10,9,-56.96,30,1],[12,4,9,10,-56.88,30,1],[10,9,4,8,177.45,30,1]],"c":[],"p":[]},"PGR":{"g":"ligand","a":["C1","C2","C3","O1","O2"],"e":["C","C","C","O","O"],"b":[[0,1,1.519,0.02],[0,3,1.408,0.02],[1,2,1.522,0.02],[1,4,1.414,0.02]],"n":[[3,0,1,109.59,3],[4,1,2,111.98,3],[4,1,0,112.04,3],[2,1,0,110.42,3]],"t":[[3,0,1,2,175.27,30,3],[4,1,0,3,-59.15,30,3]],"c":[[1,0,2,4,-2.3100882676190553]],"p":[]},"DMF":{"g":"ligand","a":["C1","C2","C","O","N"],"e":["C","C","C","O","N"],"b":[[0,4,1.444,0.02],[1,4,1.443,0.02],[2,3,1.219,0.02],[2,4,1.341,0.02]],"n":[[4,2,3,126.09,3],[2,4,1,121.4,3],[2,4,0,122.04,3],[1,4,0,116.53,3]],"t":[],"c":[],"p":[[[0,1,2,3,4],0.02]]},"TFA":{"g":"ligand","a":["C1","C2","O","F1","F2","F3","OXT"],"e":["C","C","O","F","F","F","O"],"b":[[0,1,1.553,0.02],[0,2,1.236,0.02],[0,6,1.234,0.02],[1,3,1.346,0.02],[1,4,1.344,0.02],[1,5,1.339,0.02]],"n":[[6,0,2,131.03,3],[6,0,1,115.81,3],[2,0,1,113.16,3],[5,1,4,106.56,3],[5,1,3,106.54,3],[4,1,3,106.5,3],[5,1,0,113.93,3],[4,1,0,111.98,3],[3,1,0,110.89,3]],"t":[[3,1,0,2,-67.53,30,3]],"c":[],"p":[[[0,1,2,6],0.02]]},"BU1":{"g":"ligand","a":["C1","C2","C3","C4","O5","O6"],"e":["C","C","C","C","O","O"],"b":[[0,1,1.516,0.02],[0,4,1.412,0.02],[1,2,1.524,0.02],[2,3,1.516,0.02],[3,5,1.412,0.02]],"n":[[4,0,1,109.08,3],[2,1,0,111.79,3],[3,2,1,111.78,3],[5,3,2,109.07,3]],"t":[[3,2,1,0,-179.87,30,3],[5,3,2,1,-179.9,30,3],[4,0,1,2,-179.91,30,1]],"c":[],"p":[]},"BU2":{"g":"ligand","a":["C1","O1","C2","C3","O3","C4"],"e":["C","O","C","C","O","C"],"b":[[0,1,1.413,0.02],[0,2,1.517,0.02],[2,3,1.525,0.02],[3,4,1.417,0.02],[3,5,1.522,0.02]],"n":[[2,0,1,108.68,3],[3,2,0,113.12,3],[5,3,4,111.42,3],[5,3,2,111.49,3],[4,3,2,112.02,3]],"t":[[3,2,0,1,176.61,30,3],[4,3,2,0,57.85,30,3],[5,3,2,0,-176.52,30,3]],"c":[[3,2,4,5,-2.3058383132179108]],"p":[]},"HEZ":{"g":"ligand","a":["O1","C1","C2","C3","C4","C5","C6","O6"],"e":["O","C","C","C","C","C","C","O"],"b":[[0,1,1.412,0.02],[1,2,1.516,0.02],[2,3,1.524,0.02],[3,4,1.524,0.02],[4,5,1.524,0.02],[5,6,1.516,0.02],[6,7,1.412,0.02]],"n":[[2,1,0,109.19,3],[3,2,1,112.01,3],[4,3,2,112.86,3],[5,4,3,112.85,3],[6,5,4,112.01,3],[7,6,5,109.2,3]],"t":[[3,2,1,0,179.85,30,3],[4,3,2,1,-179.94,30,3],[5,4,3,2,179.86,30,3],[6,5,4,3,179.95,30,3],[7,6,5,4,-179.99,30,3]],"c":[],"p":[]},"PDO":{"g":"ligand","a":["C1","O1","C2","C3","O3"],"e":["C","O","C","C","O"],"b":[[0,1,1.411,0.02],[0,2,1.517,0.02],[2,3,1.517,0.02],[3,4,1.411,0.02]],"n":[[2,0,1,108.85,3],[3,2,0,111.22,3],[4,3,2,108.85,3]],"t":[[4,3,2,0,-179.98,30,3],[3,2,0,1,179.83,30,3]],"c":[],"p":[]},"PGO":{"g":"ligand","a":["C1","C2","C3","O1","O2"],"e":["C","C","C","O","O"],"b":[[0,1,1.515,0.02],[0,3,1.408,0.02],[1,2,1.522,0.02],[1,4,1.415,0.02]],"n":[[3,0,1,110.24,3],[4,1,2,111.84,3],[4,1,0,108.02,3],[2,1,0,112.95,3]],"t":[[3,0,1,2,58.17,30,2],[4,1,0,3,-66.06,30,3]],"c":[[1,0,2,4,2.362095075654077]],"p":[]},"MRD":{"g":"ligand","a":["C1","C2","O2","CM","C3","C4","O4","C5"],"e":["C","C","O","C","C","C","O","C"],"b":[[0,1,1.526,0.02],[1,2,1.434,0.02],[1,3,1.523,0.02],[1,4,1.537,0.02],[4,5,1.528,0.02],[5,6,1.416,0.02],[5,7,1.518,0.02]],"n":[[4,1,3,111.93,3],[4,1,2,110.28,3],[3,1,2,105.75,3],[4,1,0,109.33,3],[3,1,0,109.85,3],[2,1,0,109.65,3],[5,4,1,116.28,3],[7,5,6,107.99,3],[7,5,4,110.86,3],[6,5,4,112.27,3]],"t":[[5,4,1,0,-179.3,30,3],[6,5,4,1,-61.47,30,3],[7,5,4,1,177.65,30,3]],"c":[[5,4,6,7,2.4376438972264354]],"p":[]},"BU3":{"g":"ligand","a":["O6","C3","C4","C2","O5","C1"],"e":["O","C","C","C","O","C"],"b":[[0,1,1.417,0.02],[1,2,1.52,0.02],[1,3,1.535,0.02],[3,4,1.418,0.02],[3,5,1.52,0.02]],"n":[[3,1,2,112.22,3],[3,1,0,111.5,3],[2,1,0,111.39,3],[5,3,4,111.38,3],[5,3,1,112.27,3],[4,3,1,111.47,3]],"t":[[4,3,1,0,64.46,30,3],[5,3,1,0,-61.3,30,3],[4,3,1,2,-61.3,30,3],[5,3,1,2,172.95,30,3]],"c":[[1,0,2,3,2.3108869906990477],[3,4,1,5,-2.3121099961864076]],"p":[]},"BEZ":{"g":"ligand","a":["C","O1","O2","C1","C2","C3","C4","C5","C6"],"e":["C","O","O","C","C","C","C","C","C"],"b":[[0,1,1.246,0.02],[0,2,1.246,0.02],[0,3,1.527,0.02],[3,4,1.394,0.02],[3,8,1.393,0.02],[4,5,1.389,0.02],[5,6,1.389,0.02],[6,7,1.389,0.02],[7,8,1.388,0.02]],"n":[[3,0,2,116.45,3],[3,0,1,116.48,3],[2,0,1,127.07,3],[8,3,4,118.33,3],[8,3,0,120.77,3],[4,3,0,120.9,3],[5,4,3,120.97,3],[6,5,4,120.1,3],[7,6,5,119.5,3],[8,7,6,120.09,3],[7,8,3,121.01,3]],"t":[[4,3,0,1,178.04,30,2]],"c":[],"p":[[[0,3,4,5,6,7,8],0.02],[[0,1,2,3],0.02]]},"BEN":{"g":"ligand","a":["C1","C2","C3","C4","C5","C6","C","N1","N2"],"e":["C","C","C","C","C","C","C","N","N"],"b":[[0,1,1.394,0.02],[0,5,1.393,0.02],[0,6,1.49,0.02],[1,2,1.388,0.02],[2,3,1.388,0.02],[3,4,1.389,0.02],[4,5,1.387,0.02],[6,7,1.277,0.02],[6,8,1.361,0.02]],"n":[[6,0,5,119.74,3],[6,0,1,120.99,3],[5,0,1,119.25,3],[2,1,0,120.27,3],[3,2,1,120.17,3],[4,3,2,119.8,3],[5,4,3,120.12,3],[4,5,0,120.38,3],[8,6,7,120.58,3],[8,6,0,114.88,3],[7,6,0,124.52,3]],"t":[[7,6,0,1,138.11,30,2]],"c":[],"p":[[[0,1,2,3,4,5,6],0.02],[[0,6,7,8],0.02]]},"DIO":{"g":"ligand","a":["C1","C2","C1'","C2'","O1","O1'"],"e":["C","C","C","C","O","O"],"b":[[0,2,1.516,0.02],[0,4,1.413,0.02],[1,3,1.516,0.02],[1,4,1.413,0.02],[2,5,1.413,0.02],[3,5,1.413,0.02]],"n":[[4,0,2,110.89,3],[4,1,3,110.84,3],[5,2,0,110.88,3],[5,3,1,110.87,3],[1,4,0,110.7,3],[3,5,2,110.73,3]],"t":[[3,1,4,0,-56.56,30,1],[2,0,4,1,56.53,30,1],[5,2,0,4,-56.56,30,1],[5,3,1,4,56.65,30,1]],"c":[],"p":[]},"ACN":{"g":"ligand","a":["C","O","C1","C2"],"e":["C","O","C","C"],"b":[[0,1,1.211,0.02],[0,2,1.505,0.02],[0,3,1.505,0.02]],"n":[[3,0,2,115.51,3],[3,0,1,122.23,3],[2,0,1,122.26,3]],"t":[],"c":[],"p":[[[0,1,2,3],0.02]]}};
Object.assign(RF.LIB, RF.LIB_EXTRA);
if (typeof module !== 'undefined' && module.exports) module.exports = RF; })(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — model I/O (PDB with ANISOU, mmCIF with _atom_site_anisotrop) and the flat atom store. */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});
const WATERS = new Set(['HOH', 'WAT', 'DOD', 'H2O', 'SOL']);
const AA = new Set(['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL', 'MSE', 'SEC', 'PYL']);
const NUC = new Set(['DA', 'DC', 'DG', 'DT', 'DU', 'A', 'C', 'G', 'U']);
const TWO_LETTER = new Set(['CL', 'NA', 'MG', 'ZN', 'CA', 'FE', 'MN', 'CO', 'NI', 'CU', 'BR', 'SE', 'CD', 'HG', 'PT', 'AU', 'AG', 'PB', 'SR', 'BA', 'CS', 'RB', 'LI', 'AL', 'GA', 'AS', 'KR', 'XE', 'YB', 'SM', 'GD', 'TB', 'EU', 'LU', 'HO', 'IR', 'OS', 'RU', 'RH', 'PD', 'MO', 'CR', 'TL', 'BI']);

function guessElement(name, resName, het) {
  const n = name.trim().toUpperCase();
  if (het && TWO_LETTER.has(resName) && TWO_LETTER.has(n.slice(0, 2))) return n.slice(0, 2);
  const s = n.replace(/^[0-9]+/, '');
  if (het && s.length >= 2 && TWO_LETTER.has(s.slice(0, 2)) && n === resName) return s.slice(0, 2);
  return (s[0] || 'C');
}

function emptyAtom() {
  return { het: false, serial: 0, name: '', altLoc: ' ', resName: '', chain: 'A', resSeq: 0, iCode: ' ', x: 0, y: 0, z: 0, occ: 1, b: 20, element: 'C', charge: '', aniso: null, segId: '' };
}

function parsePDB(text) {
  const atoms = []; let cryst = null; const header = [];
  const bySerial = new Map();
  let model = 0;
  for (const raw of text.split(/\r?\n/)) {
    const line = raw.padEnd(80);
    const rec = line.slice(0, 6);
    if (rec === 'MODEL ') { model++; if (model > 1) break; continue; }
    if (rec === 'ENDMDL') break;
    if (rec === 'CRYST1') { cryst = { cell: [6, 15, 24, 33, 40, 47].map((s, i) => Number(line.slice(s, s + (i < 3 ? 9 : 7)))), spg: line.slice(55, 66).trim() }; continue; }
    if (rec === 'HEADER' || rec === 'TITLE ' || rec === 'COMPND' || rec === 'SOURCE' || rec === 'EXPDTA' || rec === 'SEQRES' || rec === 'SSBOND' || rec === 'LINK  ' || rec === 'CISPEP') { header.push(raw); continue; }
    if (rec === 'ANISOU') {
      const serial = Number(line.slice(6, 11));
      const a = bySerial.get(line.slice(6, 27));
      if (a) a.aniso = [28, 35, 42, 49, 56, 63].map((s) => Number(line.slice(s, s + 7)) * 1e-4);
      continue;
    }
    if (rec !== 'ATOM  ' && rec !== 'HETATM') continue;
    const a = emptyAtom();
    a.het = rec === 'HETATM';
    a.serial = Number(line.slice(6, 11)) || atoms.length + 1;
    a.rawName = line.slice(12, 16);
    a.name = a.rawName.trim();
    a.altLoc = line[16] === ' ' ? ' ' : line[16];
    a.resName = line.slice(17, 20).trim();
    a.chain = line[21] === ' ' ? 'A' : line[21];
    a.resSeq = Number(line.slice(22, 26)) || 0;
    a.iCode = line[26];
    a.x = Number(line.slice(30, 38)); a.y = Number(line.slice(38, 46)); a.z = Number(line.slice(46, 54));
    a.occ = line.slice(54, 60).trim() ? Number(line.slice(54, 60)) : 1;
    a.b = line.slice(60, 66).trim() ? Number(line.slice(60, 66)) : 20;
    a.segId = line.slice(72, 76).trim();
    const el = line.slice(76, 78).trim().toUpperCase();
    a.element = el && /^[A-Z]+$/.test(el) ? el : guessElement(a.rawName, a.resName, a.het);
    a.charge = line.slice(78, 80).trim();
    atoms.push(a);
    bySerial.set(line.slice(6, 27), a);
  }
  return { atoms, cryst, header, format: 'pdb' };
}

function parseMmcif(text) {
  const blocks = RF.parseCifBlocks(text);
  const b = blocks.find((x) => RF.cifCategory(x, '_atom_site').length) || blocks[0];
  if (!b) throw new Error('No data block in the mmCIF file.');
  const rows = RF.cifCategory(b, '_atom_site');
  const atoms = []; const byId = new Map();
  let firstModel = null;
  const v = (r, k1, k2) => { const x = r[k1] !== undefined ? r[k1] : r[k2]; return x === undefined || x === '?' || x === '.' ? '' : x; };
  for (const r of rows) {
    const mdl = r.pdbx_pdb_model_num;
    if (mdl !== undefined) { if (firstModel === null) firstModel = mdl; else if (mdl !== firstModel) continue; }
    const a = emptyAtom();
    a.het = r.group_pdb === 'HETATM';
    a.serial = Number(r.id) || atoms.length + 1;
    a.name = v(r, 'auth_atom_id', 'label_atom_id').replace(/^"|"$/g, '');
    a.rawName = null;
    a.altLoc = v(r, 'label_alt_id') || ' ';
    a.resName = v(r, 'auth_comp_id', 'label_comp_id');
    a.chain = v(r, 'auth_asym_id', 'label_asym_id') || 'A';
    a.resSeq = Number(v(r, 'auth_seq_id', 'label_seq_id')) || 0;
    a.iCode = v(r, 'pdbx_pdb_ins_code') || ' ';
    a.x = Number(r.cartn_x); a.y = Number(r.cartn_y); a.z = Number(r.cartn_z);
    a.occ = r.occupancy !== undefined && isFinite(Number(r.occupancy)) ? Number(r.occupancy) : 1;
    a.b = r.b_iso_or_equiv !== undefined && isFinite(Number(r.b_iso_or_equiv)) ? Number(r.b_iso_or_equiv) : 20;
    a.element = (v(r, 'type_symbol') || guessElement(a.name, a.resName, a.het)).toUpperCase();
    a.charge = v(r, 'pdbx_formal_charge');
    atoms.push(a); byId.set(String(r.id), a);
  }
  for (const r of RF.cifCategory(b, '_atom_site_anisotrop')) {
    const a = byId.get(String(r.id)); if (!a) continue;
    const u = ['u[1][1]', 'u[2][2]', 'u[3][3]', 'u[1][2]', 'u[1][3]', 'u[2][3]'].map((k) => Number(r[k]));
    if (u.every(isFinite)) a.aniso = u;
  }
  const cell = RF.cifCategory(b, '_cell')[0];
  const sym = RF.cifCategory(b, '_symmetry')[0] || RF.cifCategory(b, '_space_group')[0];
  let cryst = null;
  if (cell && cell.length_a) {
    cryst = { cell: ['length_a', 'length_b', 'length_c', 'angle_alpha', 'angle_beta', 'angle_gamma'].map((k) => Number(cell[k])),
      spg: sym ? (sym['space_group_name_h-m'] || sym['name_h-m_alt'] || '').replace(/^['"]|['"]$/g, '') : '' };
  }
  return { atoms, cryst, header: [], format: 'cif' };
}

function parseModel(text) {
  if (/^\s*data_/m.test(text) && /_atom_site\./.test(text)) return parseMmcif(text);
  return parsePDB(text);
}

// ------------------------------------------------------------------ flat atom store used by the refinement
// U is stored as Cartesian U (Å²): [U11,U22,U33,U12,U13,U23]; iso atoms have Uiso on the diagonal.
const EIGHT_PI2 = 8 * Math.PI * Math.PI;
function buildStore(parsed, opts = {}) {
  const log = opts.log || (() => {});
  const keep = [];
  let nH = 0, nBad = 0;
  for (const a of parsed.atoms) {
    if (a.element === 'H' || a.element === 'D') { nH++; continue; }
    if (![a.x, a.y, a.z].every(isFinite)) { nBad++; continue; }
    keep.push(a);
  }
  if (nH) log(`Removed ${nH} hydrogen atoms (riding hydrogens are not modelled in this version).`);
  if (nBad) log(`Skipped ${nBad} atoms with invalid coordinates.`);
  const n = keep.length;
  const xyz = new Float64Array(3 * n), occ = new Float64Array(n), U = new Float64Array(6 * n), aniso = new Uint8Array(n);
  keep.forEach((a, i) => {
    xyz[3 * i] = a.x; xyz[3 * i + 1] = a.y; xyz[3 * i + 2] = a.z;
    occ[i] = Math.max(0, Math.min(1, a.occ));
    if (a.aniso && opts.keepAniso !== false) {
      U.set(a.aniso, 6 * i); aniso[i] = 1;
    } else {
      const u = Math.max(1, a.b) / EIGHT_PI2;
      U[6 * i] = u; U[6 * i + 1] = u; U[6 * i + 2] = u;
    }
  });
  return { atoms: keep, n, xyz, occ, U, aniso, cryst: parsed.cryst, header: parsed.header || [] };
}
function uIso(U, i) { return (U[6 * i] + U[6 * i + 1] + U[6 * i + 2]) / 3; }
function bIso(U, i) { return EIGHT_PI2 * uIso(U, i); }

// ------------------------------------------------------------------ writers
function fmtName(a) {
  if (a.rawName && a.rawName.trim() === a.name) return a.rawName;
  const nm = a.name;
  if (nm.length >= 4) return nm.slice(0, 4);
  return (a.element.length === 1 ? ' ' + nm : nm).padEnd(4);
}
function writePDB(store, cell, spgName, remarks = []) {
  const L = [];
  for (const r of remarks) L.push(('REMARK   3 ' + r).slice(0, 80));
  const p = cell.params;
  L.push('CRYST1' + p[0].toFixed(3).padStart(9) + p[1].toFixed(3).padStart(9) + p[2].toFixed(3).padStart(9) +
    p[3].toFixed(2).padStart(7) + p[4].toFixed(2).padStart(7) + p[5].toFixed(2).padStart(7) + ' ' + (spgName || 'P 1').padEnd(11) + '   1');
  for (let i = 0; i < 3; i++)
    L.push(`SCALE${i + 1}    ` + [0, 1, 2].map((j) => (Math.abs(cell.M[i * 3 + j]) < 5e-7 ? 0 : cell.M[i * 3 + j]).toFixed(6).padStart(10)).join('') + '     0.00000');
  let serial = 1, prevChain = null, prevPoly = false;
  const { atoms, xyz, occ, U, aniso } = store;
  for (let i = 0; i < store.n; i++) {
    const a = atoms[i];
    const poly = !a.het || a.resName === 'MSE';
    if (prevChain !== null && (a.chain !== prevChain || (prevPoly && !poly))) { if (prevPoly) L.push('TER   ' + String(serial++).padStart(5)); }
    prevChain = a.chain; prevPoly = poly;
    const s = String(serial++ % 100000).padStart(5);
    const name = fmtName(a);
    const mid = s + ' ' + name.slice(0, 4) + (a.altLoc || ' ') + a.resName.padStart(3).slice(0, 3) + ' ' + a.chain.slice(0, 1) + String(a.resSeq).padStart(4) + (a.iCode || ' ');
    const B = bIso(U, i);
    L.push((a.het ? 'HETATM' : 'ATOM  ') + mid + '   ' +
      xyz[3 * i].toFixed(3).padStart(8) + xyz[3 * i + 1].toFixed(3).padStart(8) + xyz[3 * i + 2].toFixed(3).padStart(8) +
      occ[i].toFixed(2).padStart(6) + Math.min(999.99, B).toFixed(2).padStart(6) + '      ' + (a.segId || '').padEnd(4) + a.element.padStart(2) + (a.charge || '').padEnd(2));
    if (aniso[i]) {
      const u = [0, 1, 2, 3, 4, 5].map((k) => String(Math.round(U[6 * i + k] * 1e4)).padStart(7)).join('');
      L.push('ANISOU' + mid + ' ' + u + '      ' + (a.segId || '').padEnd(4) + a.element.padStart(2) + (a.charge || '').padEnd(2));
    }
  }
  if (prevPoly) L.push('TER   ' + String(serial++).padStart(5));
  L.push('END');
  return L.join('\n') + '\n';
}

function cifQ(s) { s = String(s); if (s === '') return '.'; return /[\s'"]/.test(s) || /^[_#$;\[\]]/.test(s) ? (s.includes("'") ? '"' + s + '"' : "'" + s + "'") : s; }
function writeMmcif(store, cell, spgName, info = {}) {
  const L = [];
  const name = info.name || 'refined';
  L.push('data_' + name.replace(/\s+/g, '_'));
  L.push('#');
  L.push(`_software.name 'Sextant Refine'`);
  L.push(`_software.version ${cifQ(info.version || '')}`);
  L.push(`_software.classification refinement`);
  if (RF.LICENCE) L.push(`_software.description ${cifQ(RF.LICENCE.text)}`);
  L.push('#');
  const p = cell.params;
  L.push(`_cell.length_a ${p[0].toFixed(3)}`); L.push(`_cell.length_b ${p[1].toFixed(3)}`); L.push(`_cell.length_c ${p[2].toFixed(3)}`);
  L.push(`_cell.angle_alpha ${p[3].toFixed(2)}`); L.push(`_cell.angle_beta ${p[4].toFixed(2)}`); L.push(`_cell.angle_gamma ${p[5].toFixed(2)}`);
  L.push(`_symmetry.space_group_name_H-M ${cifQ(spgName || 'P 1')}`);
  L.push('#');
  if (info.refine) {
    for (const [k, v] of info.refine) L.push(`_refine.${k} ${cifQ(v)}`);
    L.push('#');
  }
  L.push('loop_');
  ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id', 'label_seq_id', 'pdbx_PDB_ins_code',
    'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy', 'B_iso_or_equiv', 'auth_seq_id', 'auth_comp_id', 'auth_asym_id', 'auth_atom_id', 'pdbx_PDB_model_num']
    .forEach((t) => L.push('_atom_site.' + t));
  const { atoms, xyz, occ, U, aniso } = store;
  for (let i = 0; i < store.n; i++) {
    const a = atoms[i];
    L.push([a.het ? 'HETATM' : 'ATOM', i + 1, a.element, cifQ(a.name), a.altLoc && a.altLoc !== ' ' ? a.altLoc : '.', a.resName, a.chain, a.het ? '.' : a.resSeq,
      a.iCode && a.iCode !== ' ' ? a.iCode : '?', xyz[3 * i].toFixed(3), xyz[3 * i + 1].toFixed(3), xyz[3 * i + 2].toFixed(3), occ[i].toFixed(2),
      bIso(U, i).toFixed(2), a.resSeq, a.resName, a.chain, cifQ(a.name), 1].join(' '));
  }
  L.push('#');
  let na = 0; for (let i = 0; i < store.n; i++) na += aniso[i];
  if (na) {
    L.push('loop_');
    ['id', 'type_symbol', 'U[1][1]', 'U[2][2]', 'U[3][3]', 'U[1][2]', 'U[1][3]', 'U[2][3]'].forEach((t) => L.push('_atom_site_anisotrop.' + t));
    for (let i = 0; i < store.n; i++) if (aniso[i]) L.push([i + 1, atoms[i].element].concat([0, 1, 2, 3, 4, 5].map((k) => U[6 * i + k].toFixed(4))).join(' '));
    L.push('#');
  }
  return L.join('\n') + '\n';
}

RF.WATERS = WATERS; RF.AA = AA; RF.NUC = NUC;
RF.parsePDB = parsePDB; RF.parseMmcif = parseMmcif; RF.parseModel = parseModel;
RF.buildStore = buildStore; RF.uIso = uIso; RF.bIso = bIso; RF.EIGHT_PI2 = EIGHT_PI2;
RF.writePDB = writePDB; RF.writeMmcif = writeMmcif; RF.guessElement = guessElement;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — topology: residues, conformers, dictionary matching, links and the restraint lists. */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});
const D2R = Math.PI / 180;

const COV_R = { C: 0.76, N: 0.71, O: 0.66, S: 1.05, P: 1.07, SE: 1.20, F: 0.57, CL: 1.02, BR: 1.20, I: 1.39, B: 0.84 };

function residueKey(a) { return a.chain + '|' + a.resSeq + '|' + (a.iCode || ' '); }

function groupResidues(store) {
  const res = [], map = new Map();
  store.atoms.forEach((a, i) => {
    const k = residueKey(a) + '|' + a.resName;
    let r = map.get(k);
    if (!r) { r = { key: k, chain: a.chain, resSeq: a.resSeq, iCode: a.iCode, resName: a.resName, atoms: [], het: a.het, index: res.length }; map.set(k, r); res.push(r); }
    r.atoms.push(i);
  });
  for (const r of res) {
    const alts = new Set();
    for (const i of r.atoms) { const al = store.atoms[i].altLoc; if (al && al !== ' ') alts.add(al); }
    r.alts = Array.from(alts).sort();
  }
  return res;
}
// atom name → atom index for one conformer ('' = no altlocs): blank atoms plus the conformer's own
function conformerMap(store, r, alt) {
  const m = new Map();
  for (const i of r.atoms) {
    const a = store.atoms[i];
    if (a.altLoc === ' ' || a.altLoc === alt || (!alt)) { if (!m.has(a.name) || a.altLoc === alt) m.set(a.name, i); }
  }
  return m;
}
function confList(r1, r2) {
  const s = new Set(r1.alts); if (r2) for (const a of r2.alts) s.add(a);
  return s.size ? Array.from(s).sort() : [''];
}

function isPeptide(entry, r) { return RF.AA.has(r.resName) || (entry && /peptide/i.test(entry.g || '')); }
function isNucleic(entry, r) { return RF.NUC.has(r.resName) || (entry && /(DNA|RNA)/i.test(entry.g || '')); }

function dist(store, i, j) {
  const x = store.xyz;
  return Math.hypot(x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]);
}
function dihedral(store, a, b, c, d) {
  const x = store.xyz;
  const p = (i) => [x[3 * i], x[3 * i + 1], x[3 * i + 2]];
  const [p0, p1, p2, p3] = [p(a), p(b), p(c), p(d)];
  const b0 = [p0[0] - p1[0], p0[1] - p1[1], p0[2] - p1[2]], b1 = [p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]], b2 = [p3[0] - p2[0], p3[1] - p2[1], p3[2] - p2[2]];
  const nb1 = Math.hypot(...b1); const u = b1.map((v) => v / nb1);
  const dot = (s, t) => s[0] * t[0] + s[1] * t[1] + s[2] * t[2];
  const v = b0.map((q, k) => q - dot(b0, u) * u[k]), w = b2.map((q, k) => q - dot(b2, u) * u[k]);
  const cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
  return Math.atan2(dot(cr, w), dot(v, w)) / D2R;
}

/* Build all restraints. Returns top = {bonds, angles, tors, chir, planes, excl (Set of 'i,j'), adpPairs, residues, report} */
function buildTopology(store, opts = {}) {
  const log = opts.log || (() => {});
  const lib = Object.assign({}, RF.LIB || {}, opts.userLib || {});
  const residues = groupResidues(store);
  const B = [], A = [], T = [], C = [], P = [];
  const seen = new Set();
  const key = (type, ids) => type + ':' + ids.join(',');
  const addBond = (i, j, d, s, tag) => { const k = key('b', i < j ? [i, j] : [j, i]); if (seen.has(k) || i === j) return; seen.add(k); B.push({ i, j, d, w: 1 / (s * s), tag }); };
  const addAngle = (i, j, k2, v, s) => { const k = key('a', i < k2 ? [i, j, k2] : [k2, j, i]); if (seen.has(k)) return; seen.add(k); A.push({ i, j, k: k2, v: v * D2R, w: 1 / (s * s * D2R * D2R) }); };
  const addTor = (i, j, k2, l, v, s, per, alts) => { const k = key('t', i < l ? [i, j, k2, l] : [l, k2, j, i]); if (seen.has(k)) return; seen.add(k); const t = { i, j, k: k2, l, v: v * D2R, w: 1 / (s * s * D2R * D2R), per: per > 0 ? per : 1 }; if (alts && alts.length) t.alts = alts.map((q) => q * D2R); T.push(t); };
  const addChir = (c, a1, a2, a3, v) => { const k = key('c', [c, a1, a2, a3]); if (seen.has(k)) return; seen.add(k); C.push({ c, a1, a2, a3, v, w: 1 / (0.2 * 0.2) }); };
  const addPlane = (ids, s) => { const sorted = ids.slice().sort((x, y) => x - y); const k = key('p', sorted); if (seen.has(k) || ids.length < 4) return; seen.add(k); P.push({ ids, w: 1 / (s * s) }); };

  const report = { noDict: new Map(), selfRestrained: [], missingAtoms: 0, extraAtoms: new Map(), links: { TRANS: 0, CIS: 0, PTRANS: 0, PCIS: 0, SS: 0, NA: 0 }, cisPeptides: [] };
  const entryOf = new Map();

  for (const r of residues) {
    const entry = lib[r.resName];
    entryOf.set(r, entry);
    if (RF.WATERS.has(r.resName)) continue;
    if (!entry) {
      if (r.atoms.length === 1) continue; // ion
      report.noDict.set(r.resName, (report.noDict.get(r.resName) || 0) + 1);
      selfRestrain(store, r, addBond, addAngle);
      continue;
    }
    for (const alt of r.alts.length ? r.alts : ['']) {
      const cm = conformerMap(store, r, alt);
      const idx = entry.a.map((nm) => (cm.has(nm) ? cm.get(nm) : -1));
      for (const nm of cm.keys()) if (!entry.a.includes(nm) && nm !== 'OXT') report.extraAtoms.set(r.resName + ':' + nm, true);
      for (const [i, j, d, s] of entry.b) if (idx[i] >= 0 && idx[j] >= 0) addBond(idx[i], idx[j], d, s, 'm');
      for (const [i, j, k, v, s] of entry.n) if (idx[i] >= 0 && idx[j] >= 0 && idx[k] >= 0) addAngle(idx[i], idx[j], idx[k], v, s);
      for (const [i, j, k, l, v, s, p, alts] of entry.t) if (idx[i] >= 0 && idx[j] >= 0 && idx[k] >= 0 && idx[l] >= 0) addTor(idx[i], idx[j], idx[k], idx[l], v, s, p, alts);
      for (const [c, a1, a2, a3, v] of entry.c) if (idx[c] >= 0 && idx[a1] >= 0 && idx[a2] >= 0 && idx[a3] >= 0) addChir(idx[c], idx[a1], idx[a2], idx[a3], v);
      for (const [ids, s] of entry.p) { const m = ids.map((q) => idx[q]).filter((q) => q >= 0); if (m.length >= 4) addPlane(m, s); }
      // C-terminal carboxylate
      if (cm.has('OXT') && cm.has('C')) {
        const c = cm.get('C'), o = cm.get('OXT');
        addBond(c, o, 1.231, 0.02, 'm');
        if (cm.has('CA')) addAngle(cm.get('CA'), c, o, 118.0, 2.0);
        if (cm.has('O')) addAngle(cm.get('O'), c, o, 124.0, 2.0);
        if (cm.has('CA') && cm.has('O')) addPlane([cm.get('CA'), c, cm.get('O'), o], 0.02);
      }
    }
  }
  if (report.noDict.size) log('No restraint dictionary for: ' + Array.from(report.noDict.keys()).join(', ') + ' — restrained to their input bond lengths and angles. Load a CIF dictionary for proper restraints.');
  if (report.extraAtoms.size) log('Atoms without dictionary restraints (name not in the library): ' + Array.from(report.extraAtoms.keys()).slice(0, 12).join(', ') + (report.extraAtoms.size > 12 ? ' …' : ''));

  // ---- links: polymer chains (consecutive residues), disulfides
  const applyLink = (name, r1, r2) => {
    const L = RF.LINKS[name];
    for (const alt of confList(r1, r2)) {
      const m1 = conformerMap(store, r1, alt), m2 = conformerMap(store, r2, alt);
      const g = (q, nm) => { const m = q === 1 ? m1 : m2; return m.has(nm) ? m.get(nm) : -1; };
      for (const [q1, n1, q2, n2, d, s] of L.bonds) { const i = g(q1, n1), j = g(q2, n2); if (i >= 0 && j >= 0) addBond(i, j, d, s, 'l'); }
      for (const [q1, n1, q2, n2, q3, n3, v, s] of L.angles) { const i = g(q1, n1), j = g(q2, n2), k = g(q3, n3); if (i >= 0 && j >= 0 && k >= 0) addAngle(i, j, k, v, s); }
      for (const [q1, n1, q2, n2, q3, n3, q4, n4, v, s, p] of L.tors) { const i = g(q1, n1), j = g(q2, n2), k = g(q3, n3), l = g(q4, n4); if (i >= 0 && j >= 0 && k >= 0 && l >= 0) addTor(i, j, k, l, v, s, p); }
      for (const [list, s] of L.planes) { const ids = list.map(([q, nm]) => g(q, nm)); if (ids.every((x) => x >= 0)) addPlane(ids, s); }
    }
    report.links[name]++;
  };
  for (let k = 0; k + 1 < residues.length; k++) {
    const r1 = residues[k], r2 = residues[k + 1];
    if (r1.chain !== r2.chain) continue;
    const e1 = entryOf.get(r1), e2 = entryOf.get(r2);
    const m1 = conformerMap(store, r1, r1.alts[0] || ''), m2 = conformerMap(store, r2, r2.alts[0] || '');
    if (isPeptide(e1, r1) && isPeptide(e2, r2) && m1.has('C') && m2.has('N')) {
      const consecutive = r2.resSeq === r1.resSeq + 1 && (!r1.iCode || r1.iCode === ' ') && (!r2.iCode || r2.iCode === ' ');
      // a residue just built into a gap is linked even before it closes; a link the user asked for (forceLinks,
      // key 'chain|resSeq' of the first residue) is made whatever the distance, so the restraints pull the gap shut
      const forced = consecutive && opts.forceLinks && opts.forceLinks.has(r1.chain + '|' + r1.resSeq);
      if (!forced && dist(store, m1.get('C'), m2.get('N')) > (consecutive ? 4.0 : 2.5)) continue;
      let cis = false;
      if (m1.has('CA') && m2.has('CA')) cis = Math.abs(dihedral(store, m1.get('CA'), m1.get('C'), m2.get('N'), m2.get('CA'))) < 30;
      const pro = r2.resName === 'PRO' || (m2.has('CD') && r2.resName === 'HYP');
      const name = pro ? (cis ? 'PCIS' : 'PTRANS') : (cis ? 'CIS' : 'TRANS');
      if (cis) report.cisPeptides.push(r1.chain + r1.resSeq + '-' + r2.resSeq);
      applyLink(name, r1, r2);
    } else if (isNucleic(e1, r1) && isNucleic(e2, r2) && m1.has("O3'") && m2.has('P')) {
      if (dist(store, m1.get("O3'"), m2.get('P')) > 2.5) continue;
      applyLink('NA', r1, r2);
    }
  }
  const cys = residues.filter((r) => r.resName === 'CYS' || r.resName === 'CSS');
  for (let a = 0; a < cys.length; a++) for (let b = a + 1; b < cys.length; b++) {
    const m1 = conformerMap(store, cys[a], cys[a].alts[0] || ''), m2 = conformerMap(store, cys[b], cys[b].alts[0] || '');
    if (!m1.has('SG') || !m2.has('SG')) continue;
    if (dist(store, m1.get('SG'), m2.get('SG')) < 2.5) applyLink('SS', cys[a], cys[b]);
  }
  const lk = report.links;
  log(`Links: ${lk.TRANS + lk.PTRANS} trans peptides, ${lk.CIS + lk.PCIS} cis${report.cisPeptides.length ? ' (' + report.cisPeptides.join(', ') + ')' : ''}, ${lk.SS} disulfides, ${lk.NA} nucleic-acid links.`);

  // ---- 1-2, 1-3, 1-4 exclusions and ADP restraint pairs
  const nb = Array.from({ length: store.n }, () => []);
  for (const b of B) { nb[b.i].push(b.j); nb[b.j].push(b.i); }
  const excl = new Set();
  const ek = (i, j) => (i < j ? i * 1048576 + j : j * 1048576 + i);
  const pairs13 = [];
  for (let i = 0; i < store.n; i++) {
    for (const j of nb[i]) {
      excl.add(ek(i, j));
      for (const k of nb[j]) if (k !== i) {
        if (!excl.has(ek(i, k)) && i < k) pairs13.push([i, k]);
        excl.add(ek(i, k));
        for (const l of nb[k]) if (l !== j && l !== i) excl.add(ek(i, l));
      }
    }
  }
  const MAIN = new Set(['N', 'CA', 'C', 'O', 'OXT', 'P', "O5'", "C5'", "C4'", "C3'", "O3'"]);
  const adpPairs = [];
  for (const b of B) {
    const mc = MAIN.has(store.atoms[b.i].name) && MAIN.has(store.atoms[b.j].name);
    adpPairs.push({ i: b.i, j: b.j, order: 2, mc });
  }
  const seen13 = new Set();
  for (const [i, k] of pairs13) {
    const kk = ek(i, k); if (seen13.has(kk)) continue; seen13.add(kk);
    const mc = MAIN.has(store.atoms[i].name) && MAIN.has(store.atoms[k].name);
    adpPairs.push({ i, j: k, order: 3, mc });
  }
  log(`Restraints: ${B.length} bonds, ${A.length} angles, ${T.length} torsions, ${C.length} chiral centres, ${P.length} planes.`);
  return { bonds: B, angles: A, tors: T, chir: C, planes: P, excl, exclKey: ek, adpPairs, residues, neighbors: nb, report };
}

function selfRestrain(store, r, addBond, addAngle) {
  const ids = r.atoms;
  const nbr = new Map(ids.map((i) => [i, []]));
  for (let a = 0; a < ids.length; a++) for (let b = a + 1; b < ids.length; b++) {
    const i = ids[a], j = ids[b];
    const ai = store.atoms[i], aj = store.atoms[j];
    if (ai.altLoc !== ' ' && aj.altLoc !== ' ' && ai.altLoc !== aj.altLoc) continue;
    const d = dist(store, i, j);
    const lim = (COV_R[ai.element] || 0.8) + (COV_R[aj.element] || 0.8) + 0.4;
    if (d < lim && d > 0.8) { addBond(i, j, d, 0.02, 's'); nbr.get(i).push(j); nbr.get(j).push(i); }
  }
  const x = store.xyz;
  for (const j of ids) {
    const nj = nbr.get(j);
    for (let a = 0; a < nj.length; a++) for (let b = a + 1; b < nj.length; b++) {
      const i = nj[a], k = nj[b];
      const u = [x[3 * i] - x[3 * j], x[3 * i + 1] - x[3 * j + 1], x[3 * i + 2] - x[3 * j + 2]];
      const v = [x[3 * k] - x[3 * j], x[3 * k + 1] - x[3 * j + 1], x[3 * k + 2] - x[3 * j + 2]];
      const c = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (Math.hypot(...u) * Math.hypot(...v));
      addAngle(i, j, k, Math.acos(Math.max(-1, Math.min(1, c))) / D2R, 3.0);
    }
  }
}

RF.buildTopology = buildTopology;
RF.groupResidues = groupResidues;
RF.dihedralDeg = dihedral;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — geometry restraint target and gradients (CPU, float64), non-bonded repulsion with
 * crystal symmetry, and ADP restraints (isotropic similarity; anisotropic rigid-bond / SIMU / ISOR). */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});
const TAU = 2 * Math.PI;

// ------------------------------------------------------------------ bonded terms
function geomTarget(top, xyz, grad, stats) {
  let E = 0;
  const S = stats ? { bond: [0, 0, 0], angle: [0, 0, 0], tors: [0, 0, 0], chir: [0, 0, 0], plane: [0, 0, 0] } : null;
  // bonds
  for (const b of top.bonds) {
    const i3 = 3 * b.i, j3 = 3 * b.j;
    const dx = xyz[i3] - xyz[j3], dy = xyz[i3 + 1] - xyz[j3 + 1], dz = xyz[i3 + 2] - xyz[j3 + 2];
    const d = Math.sqrt(dx * dx + dy * dy + dz * dz) || 1e-9;
    const dev = d - b.d;
    E += b.w * dev * dev;
    if (S) { S.bond[0]++; S.bond[1] += dev * dev; S.bond[2] = Math.max(S.bond[2], Math.abs(dev)); }
    if (grad) {
      const g = 2 * b.w * dev / d;
      grad[i3] += g * dx; grad[i3 + 1] += g * dy; grad[i3 + 2] += g * dz;
      grad[j3] -= g * dx; grad[j3 + 1] -= g * dy; grad[j3 + 2] -= g * dz;
    }
  }
  // angles
  for (const a of top.angles) {
    const i3 = 3 * a.i, j3 = 3 * a.j, k3 = 3 * a.k;
    const ux = xyz[i3] - xyz[j3], uy = xyz[i3 + 1] - xyz[j3 + 1], uz = xyz[i3 + 2] - xyz[j3 + 2];
    const vx = xyz[k3] - xyz[j3], vy = xyz[k3 + 1] - xyz[j3 + 1], vz = xyz[k3 + 2] - xyz[j3 + 2];
    const lu = Math.sqrt(ux * ux + uy * uy + uz * uz) || 1e-9, lv = Math.sqrt(vx * vx + vy * vy + vz * vz) || 1e-9;
    let c = (ux * vx + uy * vy + uz * vz) / (lu * lv);
    c = Math.max(-0.999999, Math.min(0.999999, c));
    const th = Math.acos(c);
    const dev = th - a.v;
    E += a.w * dev * dev;
    if (S) { const dd = dev * 180 / Math.PI; S.angle[0]++; S.angle[1] += dd * dd; S.angle[2] = Math.max(S.angle[2], Math.abs(dd)); }
    if (grad) {
      const s = Math.sqrt(1 - c * c);
      const f = -2 * a.w * dev / s; // dE/dc
      // dc/du = v/(lu lv) - c u/lu²
      const gux = f * (vx / (lu * lv) - c * ux / (lu * lu)), guy = f * (vy / (lu * lv) - c * uy / (lu * lu)), guz = f * (vz / (lu * lv) - c * uz / (lu * lu));
      const gvx = f * (ux / (lu * lv) - c * vx / (lv * lv)), gvy = f * (uy / (lu * lv) - c * vy / (lv * lv)), gvz = f * (uz / (lu * lv) - c * vz / (lv * lv));
      grad[i3] += gux; grad[i3 + 1] += guy; grad[i3 + 2] += guz;
      grad[k3] += gvx; grad[k3 + 1] += gvy; grad[k3 + 2] += gvz;
      grad[j3] -= gux + gvx; grad[j3 + 1] -= guy + gvy; grad[j3 + 2] -= guz + gvz;
    }
  }
  // torsions (periodic harmonic); gradient after Blondel & Karplus (1996)
  for (const t of top.tors) {
    const i3 = 3 * t.i, j3 = 3 * t.j, k3 = 3 * t.k, l3 = 3 * t.l;
    const Fx = xyz[i3] - xyz[j3], Fy = xyz[i3 + 1] - xyz[j3 + 1], Fz = xyz[i3 + 2] - xyz[j3 + 2];
    const Gx = xyz[j3] - xyz[k3], Gy = xyz[j3 + 1] - xyz[k3 + 1], Gz = xyz[j3 + 2] - xyz[k3 + 2];
    const Hx = xyz[l3] - xyz[k3], Hy = xyz[l3 + 1] - xyz[k3 + 1], Hz = xyz[l3 + 2] - xyz[k3 + 2];
    const Ax = Fy * Gz - Fz * Gy, Ay = Fz * Gx - Fx * Gz, Az = Fx * Gy - Fy * Gx; // F×G
    const Bx = Hy * Gz - Hz * Gy, By = Hz * Gx - Hx * Gz, Bz = Hx * Gy - Hy * Gx; // H×G
    const A2 = Ax * Ax + Ay * Ay + Az * Az, B2 = Bx * Bx + By * By + Bz * Bz;
    const lG = Math.sqrt(Gx * Gx + Gy * Gy + Gz * Gz);
    if (A2 < 1e-10 || B2 < 1e-10 || lG < 1e-6) continue;
    const cosp = Ax * Bx + Ay * By + Az * Bz;
    const sinp = ((By * Az - Bz * Ay) * Gx + (Bz * Ax - Bx * Az) * Gy + (Bx * Ay - By * Ax) * Gz) / lG; // (B×A)·G/|G|
    const phi = Math.atan2(sinp, cosp);
    const P = TAU / t.per;
    let dev = phi - t.v;
    dev = dev - P * Math.round(dev / P);
    if (t.alts) for (const av of t.alts) { let d2 = phi - av; d2 = d2 - P * Math.round(d2 / P); if (Math.abs(d2) < Math.abs(dev)) dev = d2; }
    E += t.w * dev * dev;
    if (S) { const dd = dev * 180 / Math.PI; S.tors[0]++; S.tors[1] += dd * dd; S.tors[2] = Math.max(S.tors[2], Math.abs(dd)); }
    if (grad) {
      const dE = 2 * t.w * dev;
      const FG = Fx * Gx + Fy * Gy + Fz * Gz, HG = Hx * Gx + Hy * Gy + Hz * Gz;
      const ai = -lG / A2, al = lG / B2;
      const aj1 = FG / (A2 * lG), bj1 = HG / (B2 * lG);
      // dφ/dri = ai·A ; dφ/drl = al·B ; dφ/drj = -ai·A + aj1·A - bj1·B ; dφ/drk = -al·B - aj1·A + bj1·B
      const cA_j = -ai + aj1, cB_j = -bj1, cA_k = -aj1, cB_k = -al + bj1;
      grad[i3] += dE * ai * Ax; grad[i3 + 1] += dE * ai * Ay; grad[i3 + 2] += dE * ai * Az;
      grad[l3] += dE * al * Bx; grad[l3 + 1] += dE * al * By; grad[l3 + 2] += dE * al * Bz;
      grad[j3] += dE * (cA_j * Ax + cB_j * Bx); grad[j3 + 1] += dE * (cA_j * Ay + cB_j * By); grad[j3 + 2] += dE * (cA_j * Az + cB_j * Bz);
      grad[k3] += dE * (cA_k * Ax + cB_k * Bx); grad[k3 + 1] += dE * (cA_k * Ay + cB_k * By); grad[k3 + 2] += dE * (cA_k * Az + cB_k * Bz);
    }
  }
  // chirality
  for (const c of top.chir) {
    const c3 = 3 * c.c, a3 = 3 * c.a1, b3 = 3 * c.a2, d3 = 3 * c.a3;
    const ax = xyz[a3] - xyz[c3], ay = xyz[a3 + 1] - xyz[c3 + 1], az = xyz[a3 + 2] - xyz[c3 + 2];
    const bx = xyz[b3] - xyz[c3], by = xyz[b3 + 1] - xyz[c3 + 1], bz = xyz[b3 + 2] - xyz[c3 + 2];
    const dx = xyz[d3] - xyz[c3], dy = xyz[d3 + 1] - xyz[c3 + 1], dz = xyz[d3 + 2] - xyz[c3 + 2];
    const cx = by * dz - bz * dy, cy = bz * dx - bx * dz, cz = bx * dy - by * dx; // b×d
    const V = ax * cx + ay * cy + az * cz;
    const dev = V - c.v;
    E += c.w * dev * dev;
    if (S) { S.chir[0]++; S.chir[1] += dev * dev; S.chir[2] = Math.max(S.chir[2], Math.abs(dev)); }
    if (grad) {
      const g = 2 * c.w * dev;
      const ga = [cx, cy, cz];
      const gb = [dy * az - dz * ay, dz * ax - dx * az, dx * ay - dy * ax]; // d×a
      const gd = [ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx]; // a×b
      for (let q = 0; q < 3; q++) {
        grad[a3 + q] += g * ga[q]; grad[b3 + q] += g * gb[q]; grad[d3 + q] += g * gd[q];
        grad[c3 + q] -= g * (ga[q] + gb[q] + gd[q]);
      }
    }
  }
  // planes: least-squares plane, deviations along the normal
  for (const p of top.planes) {
    const ids = p.ids, m = ids.length;
    let cx = 0, cy = 0, cz = 0;
    for (const i of ids) { cx += xyz[3 * i]; cy += xyz[3 * i + 1]; cz += xyz[3 * i + 2]; }
    cx /= m; cy /= m; cz /= m;
    let sxx = 0, syy = 0, szz = 0, sxy = 0, sxz = 0, syz = 0;
    for (const i of ids) {
      const x = xyz[3 * i] - cx, y = xyz[3 * i + 1] - cy, z = xyz[3 * i + 2] - cz;
      sxx += x * x; syy += y * y; szz += z * z; sxy += x * y; sxz += x * z; syz += y * z;
    }
    const n = smallestEigvec([sxx, sxy, sxz, sxy, syy, syz, sxz, syz, szz]);
    for (const i of ids) {
      const d = n[0] * (xyz[3 * i] - cx) + n[1] * (xyz[3 * i + 1] - cy) + n[2] * (xyz[3 * i + 2] - cz);
      E += p.w * d * d;
      if (S) { S.plane[0]++; S.plane[1] += d * d; S.plane[2] = Math.max(S.plane[2], Math.abs(d)); }
      if (grad) { const g = 2 * p.w * d; grad[3 * i] += g * n[0]; grad[3 * i + 1] += g * n[1]; grad[3 * i + 2] += g * n[2]; }
    }
  }
  if (S) {
    const fin = (s) => ({ n: s[0], rms: s[0] ? Math.sqrt(s[1] / s[0]) : 0, max: s[2] });
    stats.bond = fin(S.bond); stats.angle = fin(S.angle); stats.tors = fin(S.tors); stats.chir = fin(S.chir); stats.plane = fin(S.plane);
  }
  return E;
}

// symmetric 3x3 eigen-decomposition (Jacobi), returns {values (ascending), vectors (columns, row-major 3x3)}
function eigSym3(A) {
  const a = A.slice(), v = [1, 0, 0, 0, 1, 0, 0, 0, 1];
  for (let sweep = 0; sweep < 30; sweep++) {
    const off = Math.abs(a[1]) + Math.abs(a[2]) + Math.abs(a[5]);
    if (off < 1e-15) break;
    for (const [p, q] of [[0, 1], [0, 2], [1, 2]]) {
      const apq = a[p * 3 + q];
      if (Math.abs(apq) < 1e-18) continue;
      const app = a[p * 4], aqq = a[q * 4];
      const th = (aqq - app) / (2 * apq);
      const t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1));
      const c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < 3; k++) { // A = Jᵀ A J
        const akp = a[k * 3 + p], akq = a[k * 3 + q];
        a[k * 3 + p] = c * akp - s * akq; a[k * 3 + q] = s * akp + c * akq;
      }
      for (let k = 0; k < 3; k++) {
        const apk = a[p * 3 + k], aqk = a[q * 3 + k];
        a[p * 3 + k] = c * apk - s * aqk; a[q * 3 + k] = s * apk + c * aqk;
      }
      for (let k = 0; k < 3; k++) {
        const vkp = v[k * 3 + p], vkq = v[k * 3 + q];
        v[k * 3 + p] = c * vkp - s * vkq; v[k * 3 + q] = s * vkp + c * vkq;
      }
    }
  }
  const vals = [a[0], a[4], a[8]];
  const order = [0, 1, 2].sort((x, y) => vals[x] - vals[y]);
  return { values: order.map((k) => vals[k]), vectors: order.map((k) => [v[k], v[3 + k], v[6 + k]]) };
}
function smallestEigvec(A) { return eigSym3(A).vectors[0]; }

// ------------------------------------------------------------------ non-bonded repulsion (with symmetry mates)
const VDW = { C: 1.65, N: 1.55, O: 1.50, S: 1.80, P: 1.80, SE: 1.90, F: 1.47, CL: 1.75, BR: 1.85, I: 1.98 };
const POLAR = new Set(['N', 'O']);
function minContact(ei, ej, wi, wj) {
  const mi = !(ei in VDW), mj = !(ej in VDW);
  if (mi || mj) return 1.9; // metal / ion coordination
  if (POLAR.has(ei) && POLAR.has(ej)) return (wi || wj) ? 2.45 : 2.55; // hydrogen bonds allowed
  return VDW[ei] + VDW[ej] - 0.3;
}

/* Neighbour list over the model and its symmetry/lattice images. Pairs are [i, j, op] where op = -1 is
 * the identity (each pair once, i<j) and op ≥ 0 indexes images[] (ordered pairs; both directions present). */
function buildNonbonded(store, top, cell, symops, cutoffPad = 0.6) {
  const n = store.n, xyz = store.xyz;
  const els = store.atoms.map((a) => a.element);
  const water = store.atoms.map((a) => RF.WATERS.has(a.resName));
  const maxR = 3.6 + cutoffPad;
  // fractional coordinates
  const M = cell.M, O = cell.O;
  const frac = new Float64Array(3 * n);
  let lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (let i = 0; i < n; i++) {
    for (let r = 0; r < 3; r++) {
      const v = M[r * 3] * xyz[3 * i] + M[r * 3 + 1] * xyz[3 * i + 1] + M[r * 3 + 2] * xyz[3 * i + 2];
      frac[3 * i + r] = v;
    }
    for (let r = 0; r < 3; r++) { lo[r] = Math.min(lo[r], xyz[3 * i + r]); hi[r] = Math.max(hi[r], xyz[3 * i + r]); }
  }
  lo = lo.map((v) => v - maxR); hi = hi.map((v) => v + maxR);
  // images: symmetry ops × lattice shifts whose transformed model overlaps the padded box
  const images = [];
  const ext = [0, 1, 2].map((r) => Math.ceil((hi[r] - lo[r]) / cell.params[r]) + 1);
  symops.forEach((op, k) => {
    // centre of transformed model in fractional coords
    let c = [0, 0, 0];
    const tr = new Float64Array(3 * n);
    for (let i = 0; i < n; i++) {
      for (let r = 0; r < 3; r++) tr[3 * i + r] = op.R[r * 3] * frac[3 * i] + op.R[r * 3 + 1] * frac[3 * i + 1] + op.R[r * 3 + 2] * frac[3 * i + 2] + op.t[r];
    }
    for (let a = -ext[0] - 1; a <= ext[0] + 1; a++) for (let b = -ext[1] - 1; b <= ext[1] + 1; b++) for (let cc = -ext[2] - 1; cc <= ext[2] + 1; cc++) {
      const identity = k === 0 && a === 0 && b === 0 && cc === 0 && op.R.every((v, q) => v === [1, 0, 0, 0, 1, 0, 0, 0, 1][q]) && op.t.every((v) => Math.abs(v) < 1e-9);
      if (identity) continue;
      // quick reject: transformed bounding box vs padded box
      let blo = [Infinity, Infinity, Infinity], bhi = [-Infinity, -Infinity, -Infinity];
      const corners = [];
      for (let i = 0; i < n; i += Math.max(1, Math.floor(n / 400))) corners.push(i);
      let any = false;
      for (const i of corners) {
        const f = [tr[3 * i] + a, tr[3 * i + 1] + b, tr[3 * i + 2] + cc];
        const x = [O[0] * f[0] + O[1] * f[1] + O[2] * f[2], O[3] * f[0] + O[4] * f[1] + O[5] * f[2], O[6] * f[0] + O[7] * f[1] + O[8] * f[2]];
        for (let r = 0; r < 3; r++) { blo[r] = Math.min(blo[r], x[r]); bhi[r] = Math.max(bhi[r], x[r]); }
      }
      any = [0, 1, 2].every((r) => bhi[r] + 10 >= lo[r] && blo[r] - 10 <= hi[r]);
      if (!any) continue;
      // Cartesian rotation and translation: x' = Rc x + tc
      const Rc = mul3(mul3(O, op.R), M);
      const tf = [op.t[0] + a, op.t[1] + b, op.t[2] + cc];
      const tc = [O[0] * tf[0] + O[1] * tf[1] + O[2] * tf[2], O[3] * tf[0] + O[4] * tf[1] + O[5] * tf[2], O[6] * tf[0] + O[7] * tf[1] + O[8] * tf[2]];
      images.push({ Rc, tc, op: k, shift: [a, b, cc] });
    }
  });
  // spatial hash of the model atoms
  const cs = maxR;
  const hash = new Map();
  const hk = (x, y, z) => (Math.floor(x / cs) + 512) * 1048576 + (Math.floor(y / cs) + 512) * 1024 + (Math.floor(z / cs) + 512);
  for (let i = 0; i < n; i++) {
    const k = hk(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]);
    let l = hash.get(k); if (!l) { l = []; hash.set(k, l); } l.push(i);
  }
  const pairs = [];
  const altOk = (i, j) => { const a = store.atoms[i].altLoc, b = store.atoms[j].altLoc; return a === ' ' || b === ' ' || a === b; };
  const visit = (px, py, pz, cb) => {
    const gx = Math.floor(px / cs), gy = Math.floor(py / cs), gz = Math.floor(pz / cs);
    for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) for (let dz = -1; dz <= 1; dz++) {
      const l = hash.get((gx + dx + 512) * 1048576 + (gy + dy + 512) * 1024 + (gz + dz + 512));
      if (l) for (const i of l) cb(i);
    }
  };
  // identity pairs
  for (let j = 0; j < n; j++) {
    visit(xyz[3 * j], xyz[3 * j + 1], xyz[3 * j + 2], (i) => {
      if (i >= j) return;
      if (top.excl.has(top.exclKey(i, j)) || !altOk(i, j)) return;
      const d = Math.hypot(xyz[3 * i] - xyz[3 * j], xyz[3 * i + 1] - xyz[3 * j + 1], xyz[3 * i + 2] - xyz[3 * j + 2]);
      const r0 = minContact(els[i], els[j], water[i], water[j]);
      if (d < r0 + cutoffPad) pairs.push([i, j, -1, r0]);
    });
  }
  // symmetry pairs: atom i (model) against image of atom j
  images.forEach((im, k) => {
    for (let j = 0; j < n; j++) {
      const x = xyz[3 * j], y = xyz[3 * j + 1], z = xyz[3 * j + 2];
      const R = im.Rc;
      const px = R[0] * x + R[1] * y + R[2] * z + im.tc[0], py = R[3] * x + R[4] * y + R[5] * z + im.tc[1], pz = R[6] * x + R[7] * y + R[8] * z + im.tc[2];
      if (px < lo[0] || py < lo[1] || pz < lo[2] || px > hi[0] || py > hi[1] || pz > hi[2]) continue;
      visit(px, py, pz, (i) => {
        if (i === j && Math.hypot(xyz[3 * i] - px, xyz[3 * i + 1] - py, xyz[3 * i + 2] - pz) < 0.5) return; // special position
        const d = Math.hypot(xyz[3 * i] - px, xyz[3 * i + 1] - py, xyz[3 * i + 2] - pz);
        const r0 = minContact(els[i], els[j], water[i], water[j]);
        if (d < r0 + cutoffPad) pairs.push([i, j, k, r0]);
      });
    }
  });
  return { pairs, images, nSym: pairs.filter((p) => p[2] >= 0).length };
}
function mul3(A, B) {
  const C = new Array(9);
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) C[i * 3 + j] = A[i * 3] * B[j] + A[i * 3 + 1] * B[3 + j] + A[i * 3 + 2] * B[6 + j];
  return C;
}

const NB_W = 1 / (0.2 * 0.2);
function nonbondedTarget(nb, xyz, grad, stats) {
  let E = 0, nClash = 0, worst = 0, nAct = 0;
  for (const [i, j, k, r0] of nb.pairs) {
    let px = xyz[3 * j], py = xyz[3 * j + 1], pz = xyz[3 * j + 2];
    let im = null;
    if (k >= 0) {
      im = nb.images[k]; const R = im.Rc;
      const x = px, y = py, z = pz;
      px = R[0] * x + R[1] * y + R[2] * z + im.tc[0]; py = R[3] * x + R[4] * y + R[5] * z + im.tc[1]; pz = R[6] * x + R[7] * y + R[8] * z + im.tc[2];
    }
    const dx = xyz[3 * i] - px, dy = xyz[3 * i + 1] - py, dz = xyz[3 * i + 2] - pz;
    const d = Math.sqrt(dx * dx + dy * dy + dz * dz) || 1e-6;
    if (d >= r0) continue;
    const dev = r0 - d;
    const half = k >= 0 ? 0.5 : 1;
    E += half * NB_W * dev * dev;
    nAct++; if (dev > 0.4) nClash++; worst = Math.max(worst, dev);
    if (grad) {
      const g = -2 * NB_W * dev / d; // dE/dd · 1/d (full, see buildNonbonded)
      grad[3 * i] += g * dx; grad[3 * i + 1] += g * dy; grad[3 * i + 2] += g * dz;
      if (k < 0) { grad[3 * j] -= g * dx; grad[3 * j + 1] -= g * dy; grad[3 * j + 2] -= g * dz; }
    }
  }
  if (stats) stats.nonbonded = { n: nb.pairs.length, active: nAct, clashes: nClash, worst };
  return E;
}

// ------------------------------------------------------------------ ADP restraints
// Parameters per atom in B units: iso atoms one value (B), aniso atoms six (8π²·U, Cartesian).
// Input arrays: U (Å², 6 per atom), aniso flags; gradient accumulates dE/dU (Å² units, 6 per atom).
function adpTarget(top, store, U, gradU, opts = {}, stats) {
  const xyz = store.xyz, aniso = store.aniso;
  const E8 = RF.EIGHT_PI2;
  const sIsoMC2 = opts.sigmaIsoMain || 1.5, sIsoSC2 = opts.sigmaIsoSide || 2.0;
  const sRB = opts.sigmaRigidBond || 0.01, sSimu = opts.sigmaSimu || 0.04, sIsor = opts.sigmaIsor || 0.1;
  let E = 0, nIso = 0, sumIso = 0, nRB = 0, sumRB = 0;
  for (const p of top.adpPairs) {
    const i = p.i, j = p.j;
    const ai = aniso[i], aj = aniso[j];
    if (!ai && !aj) {
      // isotropic similarity in B units: ((Bi - Bj)/σ)²
      const sig = (p.mc ? sIsoMC2 : sIsoSC2) * (p.order === 3 ? 1.33 : 1);
      const bi = E8 * (U[6 * i] + U[6 * i + 1] + U[6 * i + 2]) / 3, bj = E8 * (U[6 * j] + U[6 * j + 1] + U[6 * j + 2]) / 3;
      const dev = bi - bj, w = 1 / (sig * sig);
      E += w * dev * dev; nIso++; sumIso += dev * dev;
      if (gradU) {
        const g = 2 * w * dev * E8 / 3;
        for (let q = 0; q < 3; q++) { gradU[6 * i + q] += g; gradU[6 * j + q] -= g; }
      }
      continue;
    }
    // SIMU on all six components (off-diagonals counted twice, as in the full tensor)
    const ws = 1 / (sSimu * sSimu) * (p.order === 3 ? 0.5 : 1);
    for (let q = 0; q < 6; q++) {
      const f = q < 3 ? 1 : 2;
      const dev = U[6 * i + q] - U[6 * j + q];
      E += f * ws * dev * dev;
      if (gradU) { gradU[6 * i + q] += 2 * f * ws * dev; gradU[6 * j + q] -= 2 * f * ws * dev; }
    }
    // rigid bond (1-2 only): n·Ui·n = n·Uj·n
    if (p.order === 2 && ai && aj) {
      const dx = xyz[3 * i] - xyz[3 * j], dy = xyz[3 * i + 1] - xyz[3 * j + 1], dz = xyz[3 * i + 2] - xyz[3 * j + 2];
      const l = Math.hypot(dx, dy, dz) || 1; const n = [dx / l, dy / l, dz / l];
      const c = [n[0] * n[0], n[1] * n[1], n[2] * n[2], 2 * n[0] * n[1], 2 * n[0] * n[2], 2 * n[1] * n[2]];
      let zi = 0, zj = 0;
      for (let q = 0; q < 6; q++) { zi += c[q] * U[6 * i + q]; zj += c[q] * U[6 * j + q]; }
      const dev = zi - zj, w = 1 / (sRB * sRB);
      E += w * dev * dev; nRB++; sumRB += dev * dev;
      if (gradU) for (let q = 0; q < 6; q++) { gradU[6 * i + q] += 2 * w * dev * c[q]; gradU[6 * j + q] -= 2 * w * dev * c[q]; }
    }
  }
  // ISOR (weak restraint towards isotropy) for aniso atoms
  const wI = 1 / (sIsor * sIsor);
  let nA = 0;
  for (let i = 0; i < store.n; i++) {
    if (!aniso[i]) continue;
    nA++;
    const ueq = (U[6 * i] + U[6 * i + 1] + U[6 * i + 2]) / 3;
    for (let q = 0; q < 6; q++) {
      const dev = q < 3 ? U[6 * i + q] - ueq : U[6 * i + q];
      const f = q < 3 ? 1 : 2;
      E += f * wI * dev * dev;
      if (gradU) {
        if (q < 3) { for (let r = 0; r < 3; r++) gradU[6 * i + r] += 2 * f * wI * dev * ((r === q ? 1 : 0) - 1 / 3); }
        else gradU[6 * i + q] += 2 * f * wI * dev;
      }
    }
  }
  if (stats) stats.adp = { isoPairs: nIso, rmsDeltaB: nIso ? Math.sqrt(sumIso / nIso) : 0, rigidBond: nRB, rmsRigidBond: nRB ? Math.sqrt(sumRB / nRB) : 0, nAniso: nA };
  return E;
}

// keep tensors physical: eigenvalues within [Umin, Umax] and anisotropy ≥ minRatio
function fixAdp(U, aniso, n, opts = {}) {
  const Bmin = opts.bmin || 1.0, Bmax = opts.bmax || 300;
  const Umin = Bmin / RF.EIGHT_PI2, Umax = Bmax / RF.EIGHT_PI2, ratio = opts.minRatio || 0.05;
  let changed = 0;
  for (let i = 0; i < n; i++) {
    const o = 6 * i;
    if (!aniso[i]) {
      const u = Math.min(Umax, Math.max(Umin, (U[o] + U[o + 1] + U[o + 2]) / 3));
      if (u !== U[o]) changed++;
      U[o] = U[o + 1] = U[o + 2] = u; U[o + 3] = U[o + 4] = U[o + 5] = 0;
      continue;
    }
    const A = [U[o], U[o + 3], U[o + 4], U[o + 3], U[o + 1], U[o + 5], U[o + 4], U[o + 5], U[o + 2]];
    const { values, vectors } = eigSym3(A);
    const lmax = Math.min(Umax, Math.max(values[2], Umin));
    const lo = Math.max(Umin, ratio * lmax);
    const nv = values.map((v) => Math.min(Umax, Math.max(lo, v)));
    if (nv.some((v, k) => Math.abs(v - values[k]) > 1e-12)) {
      changed++;
      const R = [0, 0, 0, 0, 0, 0];
      for (let k = 0; k < 3; k++) {
        const e = vectors[k], l = nv[k];
        R[0] += l * e[0] * e[0]; R[1] += l * e[1] * e[1]; R[2] += l * e[2] * e[2];
        R[3] += l * e[0] * e[1]; R[4] += l * e[0] * e[2]; R[5] += l * e[1] * e[2];
      }
      for (let q = 0; q < 6; q++) U[o + q] = R[q];
    }
  }
  return changed;
}
function anisotropy(U, i) {
  const o = 6 * i;
  const { values } = eigSym3([U[o], U[o + 3], U[o + 4], U[o + 3], U[o + 1], U[o + 5], U[o + 4], U[o + 5], U[o + 2]]);
  return values[2] > 0 ? values[0] / values[2] : 1;
}

RF.geomTarget = geomTarget;
RF.minContact = minContact;
RF.buildNonbonded = buildNonbonded;
RF.nonbondedTarget = nonbondedTarget;
RF.adpTarget = adpTarget;
RF.fixAdp = fixAdp;
RF.eigSym3 = eigSym3;
RF.anisotropy = anisotropy;
RF.mul3 = mul3;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — X-ray term: data preparation, structure factors and their gradients (CPU reference
 * implementation; the WebGPU backend in rf-gpu.js computes the same quantities), flat bulk-solvent mask,
 * overall anisotropic scaling, maximum-likelihood amplitude target (Lunin & Skovoroda α/β from the free set)
 * and σA-weighted map coefficients. */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});
const TAU = 2 * Math.PI, PI2 = Math.PI * Math.PI;
const MR = root.MR;

// ------------------------------------------------------------------ special functions
function logI0(x) {
  const ax = Math.abs(x);
  if (ax < 3.75) {
    const t = (x / 3.75) ** 2;
    return Math.log(1 + t * (3.5156229 + t * (3.0899424 + t * (1.2067492 + t * (0.2659732 + t * (0.0360768 + t * 0.0045813))))));
  }
  const u = 3.75 / ax;
  return ax - 0.5 * Math.log(ax) + Math.log(0.39894228 + u * (0.01328592 + u * (0.00225319 + u * (-0.00157565 + u * (0.00916281 + u * (-0.02057706 + u * (0.02635537 + u * (-0.01647633 + u * 0.00392377))))))));
}
function i1i0(x) { return MR.besselRatio(Math.abs(x)) * Math.sign(x); }
function logcosh(x) { const a = Math.abs(x); return a + Math.log1p(Math.exp(-2 * a)) - Math.LN2; }

// ------------------------------------------------------------------ form factors (IT92 4-Gaussian)
function formFactor(el, s2) {
  const c = (RF.IT92 && RF.IT92[el]) || RF.IT92.C;
  const x = s2 / 4;
  return c[8] + c[0] * Math.exp(-c[4] * x) + c[1] * Math.exp(-c[5] * x) + c[2] * Math.exp(-c[6] * x) + c[3] * Math.exp(-c[7] * x);
}

// ------------------------------------------------------------------ reflection data
function freeConvention(vals) {
  const counts = new Map();
  for (const v of vals) if (isFinite(v)) counts.set(v, (counts.get(v) || 0) + 1);
  const keys = Array.from(counts.keys()).sort((a, b) => a - b);
  if (!keys.length) return null;
  if (keys.length <= 2 && keys.every((k) => k === 0 || k === 1)) {
    // Phenix style 0/1: the rarer value is the test set
    if (keys.length === 1) return null;
    return counts.get(1) <= counts.get(0) ? 1 : 0;
  }
  return 0; // CCP4 style: 0 = free
}

/* order MTZ observation choices: columns with a sigma first (calculated or map columns such as FC, FWT, 2FOFCWT, FCTR
 * have none), amplitudes before intensities, standard labels (F, FP, FOBS, F-obs, IMEAN, I) before scaled/derived ones */
function rankObsChoices(choices) {
  const std = /^(F|FP|FOBS|F-obs|F_obs|FMEAN|F-pk|IMEAN|I|IOBS|I-obs|I_obs)$/i;
  const derived = /^(FC|FWT|DELFWT|2FOFCWT|FOFCWT|FCTR|FOSC|FX|FOFRGSLV|FMODEL|FCALC)|PH|_iso-fill|calc/i;
  const key = (c) => (c.sigLabel ? 0 : 100) + (c.intensity ? 10 : 0) + (std.test(c.label) ? 0 : derived.test(c.label) ? 5 : 2);
  return choices.slice().sort((a, b) => key(a) - key(b));
}
RF.rankObsChoices = rankObsChoices;
/* opts: {obs: column choice from MR.mtzColumnChoices, dmin, dmax, freeLabel} */
function prepareData(mtz, opts = {}) {
  const log = opts.log || (() => {});
  const cell = MR.makeCell(mtz.cell);
  const ops = mtz.symops;
  const nc = mtz.ncol, n = mtz.nref, Dt = mtz.data;
  const ih = mtz.columns.findIndex((c) => c.type === 'H');
  if (ih < 0) throw new Error('H K L columns not found in the MTZ.');
  const choice = opts.obs || rankObsChoices(MR.mtzColumnChoices(mtz))[0];
  if (!choice) throw new Error('No amplitude (F) or intensity (J) column in the MTZ.');
  let freeCol = -1;
  if (opts.freeLabel && opts.freeLabel !== '__none__') freeCol = mtz.columns.findIndex((c) => c.label === opts.freeLabel);
  if (freeCol < 0 && opts.freeLabel !== '__none__') freeCol = mtz.columns.findIndex((c) => c.type === 'I' && /free|rfree|test/i.test(c.label));
  const MT = MR.M3.T(cell.M);
  const dmin = opts.dmin || 0, dmax = opts.dmax || 1e9;
  const s2max = dmin > 0 ? 1 / (dmin * dmin) : Infinity, s2min = 1 / (dmax * dmax);
  const rows = [];
  const freeVals = [];
  for (let r = 0; r < n; r++) {
    const h = Math.round(Dt[r * nc + ih]), k = Math.round(Dt[r * nc + ih + 1]), l = Math.round(Dt[r * nc + ih + 2]);
    if (h === 0 && k === 0 && l === 0) continue;
    const q = MR.M3.vec(MT, [h, k, l]);
    const s2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
    rows.push({ r, h, k, l, s2 });
    if (freeCol >= 0) freeVals.push(Dt[r * nc + freeCol]);
  }
  const freeVal = freeCol >= 0 ? freeConvention(freeVals) : null;
  // epsilon, centric, absences
  const sel = [];
  let nAbsent = 0;
  for (const e of rows) {
    let eps = 0, absent = false, centric = false;
    for (const op of ops) {
      const S = op.R;
      const a = S[0] * e.h + S[3] * e.k + S[6] * e.l, b = S[1] * e.h + S[4] * e.k + S[7] * e.l, c = S[2] * e.h + S[5] * e.k + S[8] * e.l;
      if (Math.abs(a - e.h) < 1e-6 && Math.abs(b - e.k) < 1e-6 && Math.abs(c - e.l) < 1e-6) {
        eps++;
        const ph = e.h * op.t[0] + e.k * op.t[1] + e.l * op.t[2];
        if (Math.abs(ph - Math.round(ph)) > 1e-3) absent = true;
      }
      if (Math.abs(a + e.h) < 1e-6 && Math.abs(b + e.k) < 1e-6 && Math.abs(c + e.l) < 1e-6) centric = true;
    }
    if (absent) { nAbsent++; e.absent = true; }
    e.eps = Math.max(1, eps / Math.max(1, ops.length / uniqueRotations(ops))); // ε counts point-group ops only
    e.centric = centric;
  }
  // observations
  const obsI = choice.intensity;
  const all = [];
  for (const e of rows) {
    const v = Dt[e.r * nc + choice.index];
    const sg = choice.sigIndex >= 0 ? Dt[e.r * nc + choice.sigIndex] : NaN;
    e.obs = v; e.sig = isFinite(sg) ? Math.abs(sg) : NaN;
    if (freeCol >= 0) { const fv = Dt[e.r * nc + freeCol]; e.free = freeVal !== null && fv === freeVal; e.flagVal = fv; }
    all.push(e);
  }
  let freeGenerated = false;
  if (freeCol < 0 || freeVal === null) {
    freeGenerated = true;
    for (const e of all) { e.flagVal = hashFlag(e.h, e.k, e.l, 20); e.free = e.flagVal === 0; }
    log('No R-free flags in the MTZ: a 5% test set was generated (deterministic, by Miller index). For a model that was refined before, reuse its original test set to keep R-free honest.');
  }
  // keep: finite obs, not absent, within resolution
  const keep = all.filter((e) => isFinite(e.obs) && !e.absent && e.s2 <= s2max * (1 + 1e-9) && e.s2 >= s2min && !(obsI ? false : e.obs <= 0) && !(isFinite(e.sig) && e.sig <= 0 && false));
  if (keep.length < 100) throw new Error(`Only ${keep.length} usable reflections.`);
  // intensities → amplitudes (French & Wilson 1978, posterior mean under a Wilson prior)
  if (obsI) {
    frenchWilson(keep);
    log(`Intensities converted to amplitudes (French & Wilson).`);
  } else {
    for (const e of keep) { e.F = e.obs; e.sF = isFinite(e.sig) ? e.sig : 0; }
  }
  const good = keep.filter((e) => e.F > 0 && isFinite(e.F));
  const N = good.length;
  const out = {
    cell, ops, spgName: mtz.spgName || 'P 1', n: N, choice, freeCol, freeLabel: freeCol >= 0 ? mtz.columns[freeCol].label : 'FreeR_flag', freeVal, freeGenerated,
    hkl: new Int32Array(3 * N), s2: new Float64Array(N), eps: new Float64Array(N), centric: new Uint8Array(N),
    F: new Float64Array(N), sF: new Float64Array(N), free: new Uint8Array(N), row: new Int32Array(N), nAbsent,
    allRows: all, mtz,
  };
  good.forEach((e, i) => {
    out.hkl[3 * i] = e.h; out.hkl[3 * i + 1] = e.k; out.hkl[3 * i + 2] = e.l;
    out.s2[i] = e.s2; out.eps[i] = e.eps; out.centric[i] = e.centric ? 1 : 0;
    out.F[i] = e.F; out.sF[i] = e.sF; out.free[i] = e.free ? 1 : 0; out.row[i] = e.r;
  });
  let s2lo = Infinity, s2hi = 0, nfree = 0;
  for (let i = 0; i < N; i++) { s2lo = Math.min(s2lo, out.s2[i]); s2hi = Math.max(s2hi, out.s2[i]); nfree += out.free[i]; }
  out.dmax = 1 / Math.sqrt(s2lo); out.dmin = 1 / Math.sqrt(s2hi); out.nFree = nfree; out.nWork = N - nfree;
  out.bins = makeBins(out.s2, out.free, Math.max(6, Math.min(20, Math.floor(N / 1000))));
  out.completeness = completeness(out);
  return out;
}
function uniqueRotations(ops) {
  const u = [];
  for (const op of ops) if (!u.some((x) => x.every((v, i) => Math.abs(v - op.R[i]) < 1e-6))) u.push(op.R);
  return u.length;
}
function hashFlag(h, k, l, n) {
  let x = (h * 73856093) ^ (k * 19349663) ^ (l * 83492791);
  x = Math.imul(x ^ (x >>> 16), 0x45d9f3b); x = Math.imul(x ^ (x >>> 16), 0x45d9f3b); x ^= x >>> 16;
  return (x >>> 0) % n;
}
function makeBins(s2, free, nb) {
  const idx = Array.from(s2.keys()).sort((a, b) => s2[a] - s2[b]);
  const edges = [];
  for (let b = 1; b < nb; b++) edges.push(s2[idx[Math.floor(b * idx.length / nb)]]);
  const of = (x) => { let lo = 0, hi = edges.length; while (lo < hi) { const m = (lo + hi) >> 1; if (x < edges[m]) hi = m; else lo = m + 1; } return lo; };
  const bin = new Int32Array(s2.length);
  const lo = new Array(nb).fill(Infinity), hi = new Array(nb).fill(0);
  for (let i = 0; i < s2.length; i++) { const b = of(s2[i]); bin[i] = b; lo[b] = Math.min(lo[b], s2[i]); hi[b] = Math.max(hi[b], s2[i]); }
  return { nb, bin, of, edges, dRange: lo.map((v, b) => [1 / Math.sqrt(v), 1 / Math.sqrt(hi[b])]) };
}
function completeness(d) { return NaN; }

function frenchWilson(list) {
  // Wilson prior Σ = <I/ε> in resolution bins (centrics and acentrics together, ε-corrected)
  const s2 = Float64Array.from(list.map((e) => e.s2));
  const nb = Math.max(4, Math.min(40, Math.floor(list.length / 300)));
  const B = makeBins(s2, new Uint8Array(list.length), nb);
  const sum = new Float64Array(nb), cnt = new Float64Array(nb), cen = new Float64Array(nb);
  list.forEach((e, i) => { const b = B.bin[i]; sum[b] += Math.max(e.obs, 0) / e.eps; cnt[b]++; cen[b] += s2[i]; });
  const means = Array.from(sum, (v, b) => Math.max(v / Math.max(1, cnt[b]), 1e-6));
  const centers = Array.from(cen, (v, b) => v / Math.max(1, cnt[b]));
  const meanAt = (x) => {
    if (x <= centers[0]) return means[0];
    if (x >= centers[nb - 1]) return means[nb - 1];
    let b = 0; while (centers[b + 1] < x) b++;
    const f = (x - centers[b]) / (centers[b + 1] - centers[b]);
    return Math.exp(Math.log(means[b]) * (1 - f) + Math.log(means[b + 1]) * f);
  };
  const NQ = 96;
  for (let i = 0; i < list.length; i++) {
    const e = list[i];
    const I = e.obs, sg = isFinite(e.sig) && e.sig > 0 ? e.sig : Math.max(1e-3, Math.abs(I) * 0.05 + 1e-3);
    const S = e.eps * meanAt(e.s2);
    // integrate over F on [0, Fmax]
    const Fmax = Math.sqrt(Math.max(I, 0) + 8 * sg + 4 * S * 0.05) + 1e-6;
    let z = 0, m1 = 0, m2 = 0;
    for (let q = 1; q <= NQ; q++) {
      const F = (q - 0.5) / NQ * Fmax, J = F * F;
      const lik = -((I - J) * (I - J)) / (2 * sg * sg);
      const prior = e.centric ? -J / (2 * S) : Math.log(F + 1e-30) - J / S;
      e._tmp = undefined;
      const lw = lik + prior;
      if (q === 1) e._mx = lw; else e._mx = Math.max(e._mx, lw);
    }
    for (let q = 1; q <= NQ; q++) {
      const F = (q - 0.5) / NQ * Fmax, J = F * F;
      const lw = -((I - J) * (I - J)) / (2 * sg * sg) + (e.centric ? -J / (2 * S) : Math.log(F + 1e-30) - J / S);
      const w = Math.exp(lw - e._mx);
      z += w; m1 += w * F; m2 += w * F * F;
    }
    delete e._mx;
    const mean = m1 / z, v = Math.max(0, m2 / z - mean * mean);
    e.F = mean; e.sF = Math.sqrt(v);
  }
}

// ------------------------------------------------------------------ symmetry helpers for the model
function cartOps(cell, ops) {
  return ops.map((op) => ({ R: op.R, t: op.t, Rc: RF.mul3(RF.mul3(cell.O, op.R), cell.M) }));
}
// atoms in fractional coordinates for the kernels
function packAtoms(store, cell, U, occ) {
  const n = store.n, M = cell.M, x = store.xyz;
  const frac = new Float64Array(3 * n);
  for (let i = 0; i < n; i++) {
    const X = x[3 * i], Y = x[3 * i + 1], Z = x[3 * i + 2];
    frac[3 * i] = M[0] * X + M[1] * Y + M[2] * Z;
    frac[3 * i + 1] = M[3] * X + M[4] * Y + M[5] * Z;
    frac[3 * i + 2] = M[6] * X + M[7] * Y + M[8] * Z;
  }
  return frac;
}

// ------------------------------------------------------------------ CPU backend (float64 reference)
function elementTable(data, elements) {
  const nel = elements.length, n = data.n;
  const fe = new Float64Array(n * nel);
  for (let r = 0; r < n; r++) for (let e = 0; e < nel; e++) fe[r * nel + e] = formFactor(elements[e], data.s2[r]);
  return fe;
}

function makeCPU(data, elements, elIdx) {
  const cell = data.cell, ops = data.ops, nops = ops.length, N = data.n;
  const fe = elementTable(data, elements), nel = elements.length;
  const MT = MR.M3.T(cell.M);
  const hkl = data.hkl;
  let hmax = [0, 0, 0];
  // per reflection, per op: transformed index h_s = Rᵀh and phase shift h·t
  const hs = new Int32Array(N * nops * 3), sh = new Float64Array(N * nops), qs = new Float64Array(N * nops * 3);
  for (let r = 0; r < N; r++) {
    const h = hkl[3 * r], k = hkl[3 * r + 1], l = hkl[3 * r + 2];
    for (let o = 0; o < nops; o++) {
      const R = ops[o].R, t = ops[o].t;
      const a = R[0] * h + R[3] * k + R[6] * l, b = R[1] * h + R[4] * k + R[7] * l, c = R[2] * h + R[5] * k + R[8] * l;
      const p = (r * nops + o) * 3;
      hs[p] = Math.round(a); hs[p + 1] = Math.round(b); hs[p + 2] = Math.round(c);
      hmax = [Math.max(hmax[0], Math.abs(hs[p])), Math.max(hmax[1], Math.abs(hs[p + 1])), Math.max(hmax[2], Math.abs(hs[p + 2]))];
      sh[r * nops + o] = h * t[0] + k * t[1] + l * t[2];
      const q = MR.M3.vec(MT, [hs[p], hs[p + 1], hs[p + 2]]);
      qs[p] = q[0]; qs[p + 1] = q[1]; qs[p + 2] = q[2];
    }
  }
  const W = [2 * hmax[0] + 1, 2 * hmax[1] + 1, 2 * hmax[2] + 1];
  const tabRe = [new Float64Array(W[0]), new Float64Array(W[1]), new Float64Array(W[2])];
  const tabIm = [new Float64Array(W[0]), new Float64Array(W[1]), new Float64Array(W[2])];
  function fillTables(x) {
    for (let a = 0; a < 3; a++) {
      const hm = hmax[a], re = tabRe[a], im = tabIm[a];
      const c = Math.cos(TAU * x[a]), s = Math.sin(TAU * x[a]);
      re[hm] = 1; im[hm] = 0;
      for (let k = 1; k <= hm; k++) {
        const pr = re[hm + k - 1], pi = im[hm + k - 1];
        re[hm + k] = pr * c - pi * s; im[hm + k] = pr * s + pi * c;
        re[hm - k] = re[hm + k]; im[hm - k] = -im[hm + k];
      }
    }
  }
  // shift phases e^{2πi h·t}
  const shRe = new Float64Array(N * nops), shIm = new Float64Array(N * nops);
  for (let i = 0; i < N * nops; i++) { shRe[i] = Math.cos(TAU * sh[i]); shIm[i] = Math.sin(TAU * sh[i]); }

  return {
    name: 'CPU',
    fcalc(frac, U, occ, aniso) {
      const na = occ.length;
      const F = new Float64Array(2 * N);
      const T = new Float64Array(N);
      for (let i = 0; i < na; i++) {
        if (occ[i] === 0) continue;
        const e = elIdx[i], o6 = 6 * i;
        const isA = aniso[i];
        const ui = U[o6];
        if (!isA) for (let r = 0; r < N; r++) T[r] = occ[i] * fe[r * nel + e] * Math.exp(-2 * PI2 * ui * data.s2[r]);
        else for (let r = 0; r < N; r++) T[r] = occ[i] * fe[r * nel + e];
        for (let o = 0; o < nops; o++) {
          const R = ops[o].R, t = ops[o].t;
          const x = [R[0] * frac[3 * i] + R[1] * frac[3 * i + 1] + R[2] * frac[3 * i + 2],
            R[3] * frac[3 * i] + R[4] * frac[3 * i + 1] + R[5] * frac[3 * i + 2],
            R[6] * frac[3 * i] + R[7] * frac[3 * i + 1] + R[8] * frac[3 * i + 2]];
          // phase = h·(R x + t) = (Rᵀh)·x + h·t ; using tables of x' = R x (component-wise on h)
          fillTables(x);
          const hm0 = hmax[0], hm1 = hmax[1], hm2 = hmax[2];
          const r0 = tabRe[0], i0 = tabIm[0], r1 = tabRe[1], i1 = tabIm[1], r2 = tabRe[2], i2 = tabIm[2];
          for (let r = 0; r < N; r++) {
            const h = hkl[3 * r] + hm0, k = hkl[3 * r + 1] + hm1, l = hkl[3 * r + 2] + hm2;
            let ar = r0[h] * r1[k] - i0[h] * i1[k], ai = r0[h] * i1[k] + i0[h] * r1[k];
            const br = ar * r2[l] - ai * i2[l], bi = ar * i2[l] + ai * r2[l];
            const so = r * nops + o;
            const cr = br * shRe[so] - bi * shIm[so], ci = br * shIm[so] + bi * shRe[so];
            let w = T[r];
            if (isA) {
              const p = so * 3, q0 = qs[p], q1 = qs[p + 1], q2 = qs[p + 2];
              const qUq = U[o6] * q0 * q0 + U[o6 + 1] * q1 * q1 + U[o6 + 2] * q2 * q2 + 2 * (U[o6 + 3] * q0 * q1 + U[o6 + 4] * q0 * q2 + U[o6 + 5] * q1 * q2);
              w *= Math.exp(-2 * PI2 * qUq);
            }
            F[2 * r] += w * cr; F[2 * r + 1] += w * ci;
          }
        }
      }
      return F;
    },
    // G: dL/dFcalc (complex) per reflection. Returns {gx (frac, 3 per atom), gU (6 per atom; iso atoms in slot 0 = dL/dUiso), gocc}
    gradient(frac, U, occ, aniso, G, which = { xyz: true, adp: true, occ: false }) {
      const na = occ.length;
      const gx = new Float64Array(3 * na), gU = new Float64Array(6 * na), go = new Float64Array(na);
      const base = new Float64Array(N);
      for (let i = 0; i < na; i++) {
        const e = elIdx[i], o6 = 6 * i, isA = aniso[i], ui = U[o6];
        if (!isA) for (let r = 0; r < N; r++) base[r] = fe[r * nel + e] * Math.exp(-2 * PI2 * ui * data.s2[r]);
        else for (let r = 0; r < N; r++) base[r] = fe[r * nel + e];
        let gxa = 0, gya = 0, gza = 0, gocc = 0;
        let u0 = 0, u1 = 0, u2 = 0, u3 = 0, u4 = 0, u5 = 0;
        for (let o = 0; o < nops; o++) {
          const R = ops[o].R;
          const x = [R[0] * frac[3 * i] + R[1] * frac[3 * i + 1] + R[2] * frac[3 * i + 2],
            R[3] * frac[3 * i] + R[4] * frac[3 * i + 1] + R[5] * frac[3 * i + 2],
            R[6] * frac[3 * i] + R[7] * frac[3 * i + 1] + R[8] * frac[3 * i + 2]];
          fillTables(x);
          const hm0 = hmax[0], hm1 = hmax[1], hm2 = hmax[2];
          const r0 = tabRe[0], i0 = tabIm[0], r1 = tabRe[1], i1 = tabIm[1], r2 = tabRe[2], i2 = tabIm[2];
          let sx = 0, sy = 0, sz = 0; // Σ Im(c)·h (in the R x frame: derivative wrt x' = R x)
          for (let r = 0; r < N; r++) {
            const gr = G[2 * r], gi = G[2 * r + 1];
            if (gr === 0 && gi === 0) continue;
            const h = hkl[3 * r], k = hkl[3 * r + 1], l = hkl[3 * r + 2];
            const hh = h + hm0, kk = k + hm1, ll = l + hm2;
            const ar = r0[hh] * r1[kk] - i0[hh] * i1[kk], ai = r0[hh] * i1[kk] + i0[hh] * r1[kk];
            const br = ar * r2[ll] - ai * i2[ll], bi = ar * i2[ll] + ai * r2[ll];
            const so = r * nops + o;
            const cr = br * shRe[so] - bi * shIm[so], ci = br * shIm[so] + bi * shRe[so];
            let w = base[r];
            let q0 = 0, q1 = 0, q2 = 0;
            if (isA) {
              const p = so * 3; q0 = qs[p]; q1 = qs[p + 1]; q2 = qs[p + 2];
              const qUq = U[o6] * q0 * q0 + U[o6 + 1] * q1 * q1 + U[o6 + 2] * q2 * q2 + 2 * (U[o6 + 3] * q0 * q1 + U[o6 + 4] * q0 * q2 + U[o6 + 5] * q1 * q2);
              w *= Math.exp(-2 * PI2 * qUq);
            }
            // term = occ·w·(cr + i ci); c = conj(G)·term
            const tr = w * cr, ti = w * ci;
            const reC = gr * tr + gi * ti, imC = gr * ti - gi * tr;
            gocc += reC;
            const occReC = occ[i] * reC, occImC = occ[i] * imC;
            sx += occImC * h; sy += occImC * k; sz += occImC * l;
            if (isA) {
              const f = -2 * PI2 * occReC;
              u0 += f * q0 * q0; u1 += f * q1 * q1; u2 += f * q2 * q2; u3 += 2 * f * q0 * q1; u4 += 2 * f * q0 * q2; u5 += 2 * f * q1 * q2;
            } else {
              u0 += -2 * PI2 * occReC * data.s2[r];
            }
          }
          // dφ/dx = 2π Rᵀh  →  dL/dx = -2π Rᵀ (Σ Im(c) h)
          gxa += -TAU * (R[0] * sx + R[3] * sy + R[6] * sz);
          gya += -TAU * (R[1] * sx + R[4] * sy + R[7] * sz);
          gza += -TAU * (R[2] * sx + R[5] * sy + R[8] * sz);
        }
        gx[3 * i] = gxa; gx[3 * i + 1] = gya; gx[3 * i + 2] = gza;
        gU[o6] = u0; gU[o6 + 1] = u1; gU[o6 + 2] = u2; gU[o6 + 3] = u3; gU[o6 + 4] = u4; gU[o6 + 5] = u5;
        go[i] = gocc;
      }
      return { gx, gU, go };
    },
    destroy() {},
  };
}

// ------------------------------------------------------------------ bulk solvent mask
const MASK_R = { C: 1.775, N: 1.5, O: 1.45, S: 1.8, P: 1.8, SE: 1.9, H: 1.0 };
function solventMask(store, data, opts = {}) {
  const cell = data.cell, ops = data.ops;
  const rProbe = opts.rProbe != null ? opts.rProbe : 1.1, rShrink = opts.rShrink != null ? opts.rShrink : 0.9;
  const step = Math.max(opts.minStep || 0.45, Math.min(0.9, data.dmin / 3.5));
  const DVF = root.DVFFT;
  const N = cell.params.slice(0, 3).map((L) => DVF.niceSize(L / step));
  const [nx, ny, nz] = N, NT = nx * ny * nz;
  // 0 = protein core, 1 = accessible shell (protein unless reached by shrink), 2 = solvent
  const grid = new Uint8Array(NT).fill(2);
  const O = cell.O, M = cell.M;
  // metric tensor for fractional distance: d² = Δfᵀ G Δf, G = OᵀO
  const G = RF.mul3(MR.M3.T(O), O);
  const frac = packAtoms(store, cell);
  const inv = [1 / cell.params[0], 1 / cell.params[1], 1 / cell.params[2]];
  // conservative half-widths in grid units (use reciprocal lengths for oblique cells)
  const recipLen = [0, 1, 2].map((r) => Math.hypot(M[r * 3], M[r * 3 + 1], M[r * 3 + 2]));
  const orth = Math.abs(G[1]) < 1e-9 && Math.abs(G[2]) < 1e-9 && Math.abs(G[5]) < 1e-9;
  for (let i = 0; i < store.n; i++) {
    if (store.occ[i] <= 0) continue;
    const el = store.atoms[i].element;
    const rv = MASK_R[el] || 1.6;
    const rOut = rv + rProbe, rOut2 = rOut * rOut, rv2 = rv * rv;
    const span = [0, 1, 2].map((r) => Math.ceil(rOut * recipLen[r] * N[r]) + 1);
    for (const op of ops) {
      const R = op.R, t = op.t;
      const f = [R[0] * frac[3 * i] + R[1] * frac[3 * i + 1] + R[2] * frac[3 * i + 2] + t[0],
        R[3] * frac[3 * i] + R[4] * frac[3 * i + 1] + R[5] * frac[3 * i + 2] + t[1],
        R[6] * frac[3 * i] + R[7] * frac[3 * i + 1] + R[8] * frac[3 * i + 2] + t[2]];
      const c = [f[0] * nx, f[1] * ny, f[2] * nz];
      const c0 = c.map(Math.floor);
      for (let a = c0[0] - span[0]; a <= c0[0] + span[0] + 1; a++) {
        const da = a / nx - f[0];
        const ia = ((a % nx) + nx) % nx;
        for (let b = c0[1] - span[1]; b <= c0[1] + span[1] + 1; b++) {
          const db = b / ny - f[1];
          const ib = ((b % ny) + ny) % ny;
          const pa = G[0] * da * da + 2 * G[1] * da * db + G[4] * db * db;
          if (orth && pa > rOut2) continue;
          for (let cc = c0[2] - span[2]; cc <= c0[2] + span[2] + 1; cc++) {
            const dc = cc / nz - f[2];
            const d2 = pa + 2 * G[2] * da * dc + 2 * G[5] * db * dc + G[8] * dc * dc;
            if (d2 > rOut2) continue;
            const ic = ((cc % nz) + nz) % nz;
            const idx = ia + nx * (ib + ny * ic);
            if (d2 <= rv2) grid[idx] = 0; else if (grid[idx] === 2) grid[idx] = 1;
          }
        }
      }
    }
  }
  // shrink: shell points within rShrink of a solvent point become solvent
  const offs = [];
  const sp = [0, 1, 2].map((r) => Math.ceil(rShrink * recipLen[r] * N[r]) + 1);
  for (let a = -sp[0]; a <= sp[0]; a++) for (let b = -sp[1]; b <= sp[1]; b++) for (let c = -sp[2]; c <= sp[2]; c++) {
    const da = a / nx, db = b / ny, dc = c / nz;
    const d2 = G[0] * da * da + G[4] * db * db + G[8] * dc * dc + 2 * (G[1] * da * db + G[2] * da * dc + G[5] * db * dc);
    if (d2 <= rShrink * rShrink && (a || b || c)) offs.push([a, b, c]);
  }
  const out = new Float64Array(NT);
  for (let i = 0; i < NT; i++) out[i] = grid[i] === 2 ? 1 : 0;
  for (let ic = 0; ic < nz; ic++) for (let ib = 0; ib < ny; ib++) for (let ia = 0; ia < nx; ia++) {
    const idx = ia + nx * (ib + ny * ic);
    if (grid[idx] !== 2) continue;
    for (const [a, b, c] of offs) {
      const j = ((ia + a + nx) % nx) + nx * (((ib + b + ny) % ny) + ny * ((ic + c + nz) % nz));
      if (grid[j] === 1) out[j] = 1;
    }
  }
  let solv = 0; for (let i = 0; i < NT; i++) solv += out[i];
  return { mask: out, N, fraction: solv / NT, step };
}
function fmaskFromGrid(maskInfo, data) {
  const { mask, N } = maskInfo, [nx, ny, nz] = N, NT = nx * ny * nz;
  const re = mask, im = new Float64Array(NT);
  root.DVFFT.fft3d(re, im, N);
  const V = data.cell.volume / NT;
  const Fm = new Float64Array(2 * data.n);
  const hNyq = [nx / 2, ny / 2, nz / 2];
  for (let r = 0; r < data.n; r++) {
    const h = data.hkl[3 * r], k = data.hkl[3 * r + 1], l = data.hkl[3 * r + 2];
    if (Math.abs(h) >= hNyq[0] || Math.abs(k) >= hNyq[1] || Math.abs(l) >= hNyq[2]) continue;
    // F(h) = V/N Σ m(x) e^{+2πi h·x} = conj(DFT)(h) for real m, or DFT(-h)
    const a = ((-h % nx) + nx) % nx, b = ((-k % ny) + ny) % ny, c = ((-l % nz) + nz) % nz;
    const idx = a + nx * (b + ny * c);
    Fm[2 * r] = re[idx] * V; Fm[2 * r + 1] = im[idx] * V;
  }
  return Fm;
}

// ------------------------------------------------------------------ overall scaling: k·exp(-2π² qᵀUq)·(Fc + ksol·e^{-Bsol s²/4}·Fmask)
function anisoBasis(cell, ops) {
  const cops = cartOps(cell, ops);
  const E = [];
  for (let q = 0; q < 6; q++) {
    const u = [0, 0, 0, 0, 0, 0]; u[q] = 1;
    const T = [u[0], u[3], u[4], u[3], u[1], u[5], u[4], u[5], u[2]];
    let S = new Array(9).fill(0);
    const seen = [];
    for (const op of cops) {
      if (seen.some((s) => s.every((v, i) => Math.abs(v - op.Rc[i]) < 1e-6))) continue;
      seen.push(op.Rc);
      const X = RF.mul3(RF.mul3(op.Rc, T), MR.M3.T(op.Rc));
      for (let i = 0; i < 9; i++) S[i] += X[i];
    }
    S = S.map((v) => v / seen.length);
    E.push([S[0], S[4], S[8], S[1], S[2], S[5]]);
  }
  // Gram-Schmidt with the tensor inner product (off-diagonals weighted 2)
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + 2 * (a[3] * b[3] + a[4] * b[4] + a[5] * b[5]);
  const basis = [];
  for (const v of E) {
    let w = v.slice();
    for (const b of basis) { const d = dot(w, b); w = w.map((x, i) => x - d * b[i]); }
    const nn = Math.sqrt(dot(w, w));
    if (nn > 1e-6) basis.push(w.map((x) => x / nn));
  }
  return basis;
}
function solveSym(A, b) { // small dense Gaussian elimination
  const n = b.length, M = A.map((r, i) => r.concat([b[i]]));
  for (let c = 0; c < n; c++) {
    let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
    [M[c], M[p]] = [M[p], M[c]];
    if (Math.abs(M[c][c]) < 1e-14) continue;
    for (let r = 0; r < n; r++) if (r !== c) { const f = M[r][c] / M[c][c]; for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k]; }
  }
  return M.map((r, i) => (Math.abs(r[i]) < 1e-14 ? 0 : r[n] / r[i]));
}

function qvec(data) {
  const MT = MR.M3.T(data.cell.M), n = data.n;
  const q = new Float64Array(3 * n);
  for (let r = 0; r < n; r++) { const v = MR.M3.vec(MT, [data.hkl[3 * r], data.hkl[3 * r + 1], data.hkl[3 * r + 2]]); q[3 * r] = v[0]; q[3 * r + 1] = v[1]; q[3 * r + 2] = v[2]; }
  return q;
}

/* Fit k_sol, B_sol, k_overall and the anisotropic scale (work reflections). */
function fitScales(data, Fc, Fm, prev = {}) {
  const n = data.n;
  if (!data._q) data._q = qvec(data);
  if (!data._basis) data._basis = anisoBasis(data.cell, data.ops);
  const q = data._q, basis = data._basis, nb = basis.length;
  const work = []; for (let r = 0; r < n; r++) if (!data.free[r]) work.push(r);
  // basis quadratic forms per reflection: -2π² qᵀ E_b q
  const Q = new Float64Array(n * nb);
  for (let r = 0; r < n; r++) {
    const a = q[3 * r], b = q[3 * r + 1], c = q[3 * r + 2];
    for (let k = 0; k < nb; k++) {
      const u = basis[k];
      Q[r * nb + k] = -2 * PI2 * (u[0] * a * a + u[1] * b * b + u[2] * c * c + 2 * (u[3] * a * b + u[4] * a * c + u[5] * b * c));
    }
  }
  const sub = work.length > 20000 ? work.filter((_, i) => i % Math.ceil(work.length / 20000) === 0) : work;
  function evalSet(ksol, bsol, set, wantParams) {
    // linear LS on ln(Fo/|F|) = ln k + Σ c_b Q_b
    const P = nb + 1;
    const A = Array.from({ length: P }, () => new Array(P).fill(0)), y = new Array(P).fill(0);
    for (const r of set) {
      const e = Math.exp(-bsol * data.s2[r] / 4) * ksol;
      const fr = Fc[2 * r] + e * Fm[2 * r], fi = Fc[2 * r + 1] + e * Fm[2 * r + 1];
      const fa = Math.hypot(fr, fi);
      if (fa < 1e-6 || data.F[r] <= 0) continue;
      const w = 1; // could weight by Fo/σ
      const z = Math.log(data.F[r] / fa);
      const v = [1]; for (let k = 0; k < nb; k++) v.push(Q[r * nb + k]);
      for (let i = 0; i < P; i++) { y[i] += w * v[i] * z; for (let j = 0; j < P; j++) A[i][j] += w * v[i] * v[j]; }
    }
    for (let i = 0; i < P; i++) A[i][i] += 1e-9;
    const c = solveSym(A, y);
    // R with exact LS k for these shapes
    let sfa = 0, sff = 0;
    const kq = new Float64Array(set.length);
    set.forEach((r, j) => {
      let lnK = 0; for (let k = 0; k < nb; k++) lnK += c[k + 1] * Q[r * nb + k];
      const e = Math.exp(-bsol * data.s2[r] / 4) * ksol;
      const fa = Math.hypot(Fc[2 * r] + e * Fm[2 * r], Fc[2 * r + 1] + e * Fm[2 * r + 1]) * Math.exp(lnK);
      kq[j] = fa; sfa += data.F[r] * fa; sff += fa * fa;
    });
    const k0 = sfa / Math.max(sff, 1e-30);
    let num = 0, den = 0;
    set.forEach((r, j) => { num += Math.abs(data.F[r] - k0 * kq[j]); den += data.F[r]; });
    return { R: num / den, k0, c };
  }
  let best = null;
  for (let ks = 0.0; ks <= 0.65; ks += 0.05) for (let bs = 10; bs <= 100; bs += 10) {
    const v = evalSet(ks, bs, sub);
    if (!best || v.R < best.R) best = { ...v, ksol: ks, bsol: bs };
  }
  // local refinement
  let dk = 0.025, db = 5;
  for (let it = 0; it < 4; it++) {
    for (const ks of [best.ksol - dk, best.ksol, best.ksol + dk]) for (const bs of [best.bsol - db, best.bsol, best.bsol + db]) {
      if (ks < 0 || bs < 5) continue;
      const v = evalSet(ks, bs, sub);
      if (v.R < best.R) best = { ...v, ksol: ks, bsol: bs };
    }
    dk /= 2; db /= 2;
  }
  const fin = evalSet(best.ksol, best.bsol, work);
  // the log-linear fit weights weak, noisy reflections as much as strong ones; finish with least squares on the
  // amplitudes themselves (Gauss–Newton on ln k and the anisotropic coefficients), the quantity R measures
  if (prev.ampLS !== false) {
    const P = nb + 1, c = fin.c.slice(); c[0] = Math.log(Math.max(fin.k0, 1e-12)); // the model is k0·exp(Σ c_b Q_b)·|F|
    const e0 = (r) => Math.exp(-best.bsol * data.s2[r] / 4) * best.ksol;
    const fa = new Float64Array(n); for (const r of work) { const e = e0(r); fa[r] = Math.hypot(Fc[2 * r] + e * Fm[2 * r], Fc[2 * r + 1] + e * Fm[2 * r + 1]); }
    const ssq = (cc) => { let s0 = 0; for (const r of work) { let l = cc[0]; for (let k = 0; k < nb; k++) l += cc[k + 1] * Q[r * nb + k]; const d = data.F[r] - Math.exp(l) * fa[r]; s0 += d * d; } return s0; };
    let cur = ssq(c), lam = 1e-3;
    for (let it = 0; it < 12; it++) {
      const A = Array.from({ length: P }, () => new Array(P).fill(0)), y = new Array(P).fill(0);
      for (const r of work) {
        let l = c[0]; for (let k = 0; k < nb; k++) l += c[k + 1] * Q[r * nb + k];
        const m = Math.exp(l) * fa[r], d = data.F[r] - m;
        const v = [m]; for (let k = 0; k < nb; k++) v.push(m * Q[r * nb + k]);
        for (let i = 0; i < P; i++) { y[i] += v[i] * d; for (let j = 0; j < P; j++) A[i][j] += v[i] * v[j]; }
      }
      for (let i = 0; i < P; i++) A[i][i] *= 1 + lam;
      const dc = solveSym(A, y), c2 = c.map((x, i) => x + dc[i]), s2 = ssq(c2);
      if (s2 < cur) { c.splice(0, P, ...c2); const gain = (cur - s2) / cur; cur = s2; lam = Math.max(1e-6, lam / 3); if (gain < 1e-6) break; } else { lam *= 10; if (lam > 1e3) break; }
    }
    // back to the {k0, c} form used below (k0 carries ln k); kept only if R improves
    let num = 0, den = 0; for (const r of work) { let l = c[0]; for (let k = 0; k < nb; k++) l += c[k + 1] * Q[r * nb + k]; num += Math.abs(data.F[r] - Math.exp(l) * fa[r]); den += data.F[r]; }
    const R2 = num / den;
    if (isFinite(R2) && R2 < fin.R) { fin.k0 = Math.exp(c[0]); fin.c = [0].concat(c.slice(1)); fin.R = R2; }
  }
  const Uani = [0, 0, 0, 0, 0, 0];
  for (let k = 0; k < nb; k++) for (let i = 0; i < 6; i++) Uani[i] += fin.c[k + 1] * basis[k][i];
  // per-reflection total scale
  const kTot = new Float64Array(n), kMask = new Float64Array(n);
  for (let r = 0; r < n; r++) {
    let lnK = 0; for (let k = 0; k < nb; k++) lnK += fin.c[k + 1] * Q[r * nb + k];
    kTot[r] = fin.k0 * Math.exp(lnK);
    kMask[r] = best.ksol * Math.exp(-best.bsol * data.s2[r] / 4);
  }
  // report anisotropic B (Cartesian) with the isotropic part removed
  const Bani = Uani.map((u) => u * RF.EIGHT_PI2);
  const Biso = (Bani[0] + Bani[1] + Bani[2]) / 3;
  return { ksol: best.ksol, bsol: best.bsol, k: fin.k0, Uani, Bani, Biso, kTot, kMask, Rwork: fin.R };
}
function fmodel(data, Fc, Fm, sc) {
  const n = data.n, out = new Float64Array(2 * n);
  for (let r = 0; r < n; r++) {
    out[2 * r] = sc.kTot[r] * (Fc[2 * r] + sc.kMask[r] * Fm[2 * r]);
    out[2 * r + 1] = sc.kTot[r] * (Fc[2 * r + 1] + sc.kMask[r] * Fm[2 * r + 1]);
  }
  return out;
}
function rfactors(data, Fmod) {
  let nw = 0, dw = 0, nf = 0, df = 0;
  for (let r = 0; r < data.n; r++) {
    const fa = Math.hypot(Fmod[2 * r], Fmod[2 * r + 1]);
    const d = Math.abs(data.F[r] - fa);
    if (data.free[r]) { nf += d; df += data.F[r]; } else { nw += d; dw += data.F[r]; }
  }
  return { rwork: nw / dw, rfree: df ? nf / df : NaN };
}
function rByBin(data, Fmod) {
  const B = data.bins, out = Array.from({ length: B.nb }, () => ({ nw: 0, dw: 0, nf: 0, df: 0, cw: 0, cf: 0 }));
  for (let r = 0; r < data.n; r++) {
    const fa = Math.hypot(Fmod[2 * r], Fmod[2 * r + 1]);
    const d = Math.abs(data.F[r] - fa), o = out[B.bin[r]];
    if (data.free[r]) { o.nf += d; o.df += data.F[r]; o.cf++; } else { o.nw += d; o.dw += data.F[r]; o.cw++; }
  }
  return out.map((o, b) => ({ d: B.dRange[b], rwork: o.nw / o.dw, rfree: o.df ? o.nf / o.df : NaN, nwork: o.cw, nfree: o.cf }));
}

// ------------------------------------------------------------------ maximum-likelihood target
function mlBins(data) {
  // bins for α/β with enough test reflections (≥ ~60 per bin)
  if (data._mlb) return data._mlb;
  const nb = Math.max(3, Math.min(30, Math.floor(data.nFree / 60)));
  data._mlb = makeBins(data.s2, data.free, nb);
  return data._mlb;
}
function mlTerm(Fo, sF, Fm, eps, centric, a, b) {
  // returns [L, dL/dα, dL/dβ, dL/dFm, m (FOM), X]
  if (centric) {
    const S = eps * b + sF * sF;
    const Y = a * Fo * Fm / S;
    const th = Math.tanh(Y);
    const L = 0.5 * Math.log(Math.PI * S / 2) + (Fo * Fo + a * a * Fm * Fm) / (2 * S) - logcosh(Y);
    const dS = 0.5 / S - (Fo * Fo + a * a * Fm * Fm) / (2 * S * S) + th * Y / S;
    return [L, a * Fm * Fm / S - Fo * Fm / S * th, dS * eps, a * a * Fm / S - a * Fo / S * th, th];
  }
  const S = eps * b + 2 * sF * sF;
  const X = 2 * a * Fo * Fm / S;
  const m = i1i0(X);
  const L = Math.log(S) - Math.log(2 * Fo) + (Fo * Fo + a * a * Fm * Fm) / S - logI0(X);
  const dS = 1 / S - (Fo * Fo + a * a * Fm * Fm) / (S * S) + m * X / S;
  return [L, 2 * a * Fm * Fm / S - 2 * Fo * Fm / S * m, dS * eps, 2 * a * a * Fm / S - 2 * a * Fo / S * m, m];
}
function estimateAlphaBeta(data, Fmod) {
  const B = mlBins(data), nb = B.nb;
  const useAll = data.nFree < 200;
  const members = Array.from({ length: nb }, () => []);
  for (let r = 0; r < data.n; r++) if (useAll || data.free[r]) members[B.bin[r]].push(r);
  const alpha = new Float64Array(nb), beta = new Float64Array(nb), cen = new Float64Array(nb);
  for (let b = 0; b < nb; b++) {
    const m = members[b];
    let so = 0, sc = 0, ss = 0;
    for (const r of m) { const fm = Math.hypot(Fmod[2 * r], Fmod[2 * r + 1]); so += data.F[r] * data.F[r] / data.eps[r]; sc += fm * fm / data.eps[r]; ss += data.s2[r]; }
    cen[b] = ss / Math.max(1, m.length);
    // start: α from the correlation, β from residual variance
    let a = Math.sqrt(so / Math.max(sc, 1e-12)) * 0.8, bb = Math.max(so / Math.max(1, m.length) * 0.3, 1e-6);
    let la = Math.log(a), lb = Math.log(bb);
    const f = (la, lb) => {
      const A = Math.exp(la), Bv = Math.exp(lb);
      let L = 0, ga = 0, gb = 0;
      for (const r of m) {
        const fm = Math.hypot(Fmod[2 * r], Fmod[2 * r + 1]);
        const t = mlTerm(data.F[r], data.sF[r], fm, data.eps[r], data.centric[r], A, Bv);
        L += t[0]; ga += t[1] * A; gb += t[2] * Bv;
      }
      return [L, ga, gb];
    };
    // small BFGS in (ln α, ln β)
    let [L, ga, gb] = f(la, lb);
    let H = [[1, 0], [0, 1]];
    const sc0 = 1 / Math.max(1, Math.hypot(ga, gb));
    H = [[sc0, 0], [0, sc0]];
    for (let it = 0; it < 60; it++) {
      const p = [-(H[0][0] * ga + H[0][1] * gb), -(H[1][0] * ga + H[1][1] * gb)];
      let step = 1, nl, ng1, ng2, ok = false;
      for (let ls = 0; ls < 30; ls++) {
        [nl, ng1, ng2] = f(la + step * p[0], lb + step * p[1]);
        if (nl <= L + 1e-4 * step * (ga * p[0] + gb * p[1])) { ok = true; break; }
        step *= 0.5;
      }
      if (!ok) break;
      const s = [step * p[0], step * p[1]], y = [ng1 - ga, ng2 - gb];
      la += s[0]; lb += s[1];
      const conv = Math.abs(L - nl) < 1e-7 * Math.abs(L);
      L = nl; ga = ng1; gb = ng2;
      const sy = s[0] * y[0] + s[1] * y[1];
      if (sy > 1e-12) {
        const Hy = [H[0][0] * y[0] + H[0][1] * y[1], H[1][0] * y[0] + H[1][1] * y[1]];
        const yHy = y[0] * Hy[0] + y[1] * Hy[1];
        for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) H[i][j] += ((sy + yHy) * s[i] * s[j]) / (sy * sy) - (Hy[i] * s[j] + s[i] * Hy[j]) / sy;
      }
      if (conv) break;
    }
    alpha[b] = Math.exp(la); beta[b] = Math.exp(lb);
  }
  // smooth α (3-point) and interpolate in s²
  const aS = alpha.map((v, i) => (alpha[Math.max(0, i - 1)] + 2 * v + alpha[Math.min(nb - 1, i + 1)]) / 4);
  const bS = beta.map((v, i) => Math.exp((Math.log(beta[Math.max(0, i - 1)]) + 2 * Math.log(v) + Math.log(beta[Math.min(nb - 1, i + 1)])) / 4));
  const at = (arr, x, log) => {
    if (x <= cen[0]) return arr[0];
    if (x >= cen[nb - 1]) return arr[nb - 1];
    let b = 0; while (cen[b + 1] < x) b++;
    const f = (x - cen[b]) / (cen[b + 1] - cen[b]);
    return log ? Math.exp(Math.log(arr[b]) * (1 - f) + Math.log(arr[b + 1]) * f) : arr[b] * (1 - f) + arr[b + 1] * f;
  };
  const A = new Float64Array(data.n), Bt = new Float64Array(data.n);
  for (let r = 0; r < data.n; r++) { A[r] = Math.max(1e-4, at(aS, data.s2[r], false)); Bt[r] = at(bS, data.s2[r], true); }
  return { alpha: A, beta: Bt, perBin: { alpha: Array.from(aS), beta: Array.from(bS), s2: Array.from(cen) }, useAll };
}
/* ML target over work reflections; returns L and G = dL/dFcalc (complex), with Fmodel = kTot(Fc + kMask Fm). */
function mlTarget(data, Fmod, sc, ab, wantGrad = true, useFree = false) {
  const n = data.n;
  const G = wantGrad ? new Float64Array(2 * n) : null;
  let L = 0, Lfree = 0;
  for (let r = 0; r < n; r++) {
    const fm = Math.hypot(Fmod[2 * r], Fmod[2 * r + 1]);
    const t = mlTerm(data.F[r], data.sF[r], fm, data.eps[r], data.centric[r], ab.alpha[r], ab.beta[r]);
    if (data.free[r] && !useFree) { Lfree += t[0]; continue; }
    L += t[0];
    if (G && fm > 1e-9) {
      const g = t[3] * sc.kTot[r] / fm;
      G[2 * r] = g * Fmod[2 * r]; G[2 * r + 1] = g * Fmod[2 * r + 1];
    }
  }
  return { L, Lfree, G };
}
/* least-squares target Σ(Fo - |Fmodel|)² (used for comparison and at very low resolution) */
function lsTarget(data, Fmod, sc, wantGrad = true) {
  const n = data.n, G = wantGrad ? new Float64Array(2 * n) : null;
  let L = 0, sw = 0;
  for (let r = 0; r < n; r++) if (!data.free[r]) sw += data.F[r] * data.F[r];
  for (let r = 0; r < n; r++) {
    if (data.free[r]) continue;
    const fm = Math.hypot(Fmod[2 * r], Fmod[2 * r + 1]);
    const d = fm - data.F[r];
    L += d * d / sw;
    if (G && fm > 1e-9) { const g = 2 * d / sw * sc.kTot[r] / fm; G[2 * r] = g * Fmod[2 * r]; G[2 * r + 1] = g * Fmod[2 * r + 1]; }
  }
  return { L, G };
}

// σA-style map coefficients from the ML parameters: 2mFo−DFc (mFo for centrics), mFo−DFc, FOM
function mapCoefficients(data, Fmod, ab) {
  const n = data.n;
  const out = { FWT: new Float64Array(n), PHWT: new Float64Array(n), DELFWT: new Float64Array(n), PHDELWT: new Float64Array(n), FOM: new Float64Array(n), FMODEL: new Float64Array(n), PHIFMODEL: new Float64Array(n) };
  let sfom = 0;
  for (let r = 0; r < n; r++) {
    const fm = Math.hypot(Fmod[2 * r], Fmod[2 * r + 1]);
    const ph = Math.atan2(Fmod[2 * r + 1], Fmod[2 * r]) * 180 / Math.PI;
    const t = mlTerm(data.F[r], data.sF[r], fm, data.eps[r], data.centric[r], ab.alpha[r], ab.beta[r]);
    const m = t[4], D = ab.alpha[r];
    sfom += m;
    const fwt = data.centric[r] ? m * data.F[r] : 2 * m * data.F[r] - D * fm;
    const dwt = m * data.F[r] - D * fm;
    const put = (v, p) => (v < 0 ? [-v, wrap(p + 180)] : [v, wrap(p)]);
    [out.FWT[r], out.PHWT[r]] = put(fwt, ph);
    [out.DELFWT[r], out.PHDELWT[r]] = put(dwt, ph);
    out.FOM[r] = m; out.FMODEL[r] = fm; out.PHIFMODEL[r] = wrap(ph);
  }
  out.meanFOM = sfom / n;
  return out;
}
function wrap(p) { let v = p % 360; if (v < 0) v += 360; return v >= 360 ? 0 : v; }

RF.formFactor = formFactor; RF.logI0 = logI0; RF.i1i0 = i1i0;
RF.prepareData = prepareData; RF.makeCPU = makeCPU; RF.packAtoms = packAtoms; RF.cartOps = cartOps;
RF.solventMask = solventMask; RF.fmaskFromGrid = fmaskFromGrid; RF.fitScales = fitScales; RF.fmodel = fmodel;
RF.rfactors = rfactors; RF.rByBin = rByBin; RF.estimateAlphaBeta = estimateAlphaBeta; RF.mlTarget = mlTarget; RF.lsTarget = lsTarget;
RF.mapCoefficients = mapCoefficients; RF.mlTerm = mlTerm; RF.anisoBasis = anisoBasis; RF.hashFlag = hashFlag; RF.elementTable = elementTable;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — WebGPU backend: structure factors and their gradients by direct summation over atoms
 * and symmetry operators (exact, no FFT aliasing). Same interface as RF.makeCPU. */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});

const WGSL_HEAD = /* wgsl */`
const TAU: f32 = 6.283185307179586;
const PI2x2: f32 = 19.739208802178716; // 2π²
struct P {
  nrefl: u32, natoms: u32, nops: u32, nel: u32,
  off: u32, count: u32, p0: u32, p1: u32,
  m0: vec4<f32>, m1: vec4<f32>, m2: vec4<f32>,   // rows of Mᵀ (reciprocal orthogonalisation): q = Mᵀ h
};
@group(0) @binding(0) var<uniform> P_: P;
@group(0) @binding(1) var<uniform> OPS: array<vec4<f32>, 384>;   // per op: R row0 (xyz) + t.x, row1 + t.y, row2 + t.z, unused
@group(0) @binding(2) var<storage, read> HKL: array<vec4<f32>>;   // h, k, l, s²
@group(0) @binding(3) var<storage, read> A0: array<vec4<f32>>;    // frac x, y, z, occ
@group(0) @binding(4) var<storage, read> A1: array<vec4<f32>>;    // U11, U22, U33, U12 (Cartesian Å²)
@group(0) @binding(5) var<storage, read> A2: array<vec4<f32>>;    // U13, U23, element, aniso flag
@group(0) @binding(6) var<storage, read> FE: array<f32>;          // form factors [refl][element]
fn hsOf(h: vec3<f32>, o: u32) -> vec4<f32> {
  // hs = Rᵀ h ; shift = h·t
  let r0 = OPS[4u * o]; let r1 = OPS[4u * o + 1u]; let r2 = OPS[4u * o + 2u];
  let hs = h.x * r0.xyz + h.y * r1.xyz + h.z * r2.xyz;
  let sh = h.x * r0.w + h.y * r1.w + h.z * r2.w;
  return vec4<f32>(hs, sh);
}
fn qOf(hs: vec3<f32>) -> vec3<f32> {
  return vec3<f32>(dot(P_.m0.xyz, hs), dot(P_.m1.xyz, hs), dot(P_.m2.xyz, hs));
}
fn qUq(q: vec3<f32>, u1: vec4<f32>, u2: vec4<f32>) -> f32 {
  return u1.x * q.x * q.x + u1.y * q.y * q.y + u1.z * q.z * q.z + 2.0 * (u1.w * q.x * q.y + u2.x * q.x * q.z + u2.y * q.y * q.z);
}
`;

const WGSL_FCALC = WGSL_HEAD + /* wgsl */`
@group(0) @binding(7) var<storage, read_write> OUT: array<vec2<f32>>;
var<workgroup> t0: array<vec4<f32>, 64>;
var<workgroup> t1: array<vec4<f32>, 64>;
var<workgroup> t2: array<vec4<f32>, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let lid = (wid.x + wid.y * nwg.x) * 64u + li;
  let valid = lid < P_.count;
  let r = P_.off + lid;
  var hv = vec4<f32>(0.0);
  if (valid) { hv = HKL[r]; }
  let h = hv.xyz; let s2 = hv.w;
  var acc = vec2<f32>(0.0);
  let ntiles = (P_.natoms + 63u) / 64u;
  for (var t = 0u; t < ntiles; t = t + 1u) {
    let ai = t * 64u + li;
    if (ai < P_.natoms) { t0[li] = A0[ai]; t1[li] = A1[ai]; t2[li] = A2[ai]; } else { t0[li] = vec4<f32>(0.0); t1[li] = vec4<f32>(0.0); t2[li] = vec4<f32>(0.0); }
    workgroupBarrier();
    if (valid) {
      let lim = min(64u, P_.natoms - t * 64u);
      for (var m = 0u; m < lim; m = m + 1u) {
        let a0 = t0[m]; let a1 = t1[m]; let a2 = t2[m];
        if (a0.w == 0.0) { continue; }
        var base = a0.w * FE[r * P_.nel + u32(a2.z)];
        let aniso = a2.w > 0.5;
        if (!aniso) { base = base * exp(-PI2x2 * a1.x * s2); }
        var s = vec2<f32>(0.0);
        for (var o = 0u; o < P_.nops; o = o + 1u) {
          let hs = hsOf(h, o);
          let ph = TAU * fract(dot(hs.xyz, a0.xyz) + hs.w);
          var w = 1.0;
          if (aniso) { w = exp(-PI2x2 * qUq(qOf(hs.xyz), a1, a2)); }
          s = s + w * vec2<f32>(cos(ph), sin(ph));
        }
        acc = acc + base * s;
      }
    }
    workgroupBarrier();
  }
  if (valid) { OUT[r] = acc; }
}`;

const WGSL_GRAD = WGSL_HEAD + /* wgsl */`
@group(0) @binding(7) var<storage, read> G: array<vec2<f32>>;
@group(0) @binding(8) var<storage, read_write> OUT: array<vec4<f32>>;  // per atom: (gx,gy,gz,gocc), (gU11,gU22,gU33,gU12), (gU13,gU23,0,0)
var<workgroup> r0: array<vec4<f32>, 64>;
var<workgroup> r1: array<vec4<f32>, 64>;
var<workgroup> r2: array<vec2<f32>, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let wl = wid.x + wid.y * nwg.x;
  if (wl >= P_.count) { return; }
  let ai = P_.off + wl;
  let a0 = A0[ai]; let a1 = A1[ai]; let a2 = A2[ai];
  let el = u32(a2.z);
  let aniso = a2.w > 0.5;
  var gx = vec3<f32>(0.0); var gocc = 0.0;
  var gu1 = vec4<f32>(0.0); var gu2 = vec2<f32>(0.0);
  for (var r = li; r < P_.nrefl; r = r + 64u) {
    let g = G[r];
    if (g.x == 0.0 && g.y == 0.0) { continue; }
    let hv = HKL[r];
    var base = FE[r * P_.nel + el];
    if (!aniso) { base = base * exp(-PI2x2 * a1.x * hv.w); }
    for (var o = 0u; o < P_.nops; o = o + 1u) {
      let hs = hsOf(hv.xyz, o);
      let ph = TAU * fract(dot(hs.xyz, a0.xyz) + hs.w);
      var w = base;
      var q = vec3<f32>(0.0);
      if (aniso) { q = qOf(hs.xyz); w = w * exp(-PI2x2 * qUq(q, a1, a2)); }
      let tr = w * cos(ph); let ti = w * sin(ph);
      let reC = g.x * tr + g.y * ti;
      let imC = g.x * ti - g.y * tr;
      gocc = gocc + reC;
      gx = gx - TAU * a0.w * imC * hs.xyz;
      let f = -PI2x2 * a0.w * reC;
      if (aniso) {
        gu1 = gu1 + f * vec4<f32>(q.x * q.x, q.y * q.y, q.z * q.z, 2.0 * q.x * q.y);
        gu2 = gu2 + f * vec2<f32>(2.0 * q.x * q.z, 2.0 * q.y * q.z);
      } else {
        gu1.x = gu1.x + f * hv.w;
      }
    }
  }
  r0[li] = vec4<f32>(gx, gocc); r1[li] = gu1; r2[li] = gu2;
  workgroupBarrier();
  for (var s = 32u; s > 0u; s = s >> 1u) {
    if (li < s) { r0[li] = r0[li] + r0[li + s]; r1[li] = r1[li] + r1[li + s]; r2[li] = r2[li] + r2[li + s]; }
    workgroupBarrier();
  }
  if (li == 0u) { OUT[3u * ai] = r0[0]; OUT[3u * ai + 1u] = r1[0]; OUT[3u * ai + 2u] = vec4<f32>(r2[0], 0.0, 0.0); }
}`;

async function requestDevice() {
  const nav = typeof navigator !== 'undefined' ? navigator : null;
  if (!nav || !nav.gpu) return null;
  let adapter;
  try { adapter = await nav.gpu.requestAdapter({ powerPreference: 'high-performance' }); } catch (e) { return null; }
  if (!adapter) return null;
  const want = Math.min(adapter.limits.maxStorageBufferBindingSize, 1024 * 1024 * 1024);
  const device = await adapter.requestDevice({ requiredLimits: { maxStorageBufferBindingSize: want, maxBufferSize: Math.min(adapter.limits.maxBufferSize, 1024 * 1024 * 1024) } });
  const info = adapter.info || {};
  return { device, adapterName: [info.vendor, info.architecture, info.device, info.description].filter(Boolean).join(' ') || 'GPU' };
}

/* Build a GPU backend bound to one data set and one element list. */
async function makeGPU(data, elements, elIdx, dev) {
  dev = dev || await requestDevice();
  if (!dev) return null;
  const device = dev.device;
  const U = GPUBufferUsage;
  const errors = []; let lost = false;
  device.lost.then((i) => { lost = true; errors.push('device lost: ' + (i.message || i.reason)); });
  device.addEventListener && device.addEventListener('uncapturederror', (e) => errors.push(e.error.message));
  const ops = data.ops, nops = ops.length;
  if (nops > 96) throw new Error('More than 96 symmetry operators are not supported.');
  const N = data.n, nel = elements.length;
  const align = (n) => Math.max(16, Math.ceil(n / 16) * 16);
  const buf = (arr, usage) => { const b = device.createBuffer({ size: align(arr.byteLength), usage: usage | U.COPY_DST }); device.queue.writeBuffer(b, 0, arr.buffer, arr.byteOffset, arr.byteLength); return b; };
  // static buffers
  const opsArr = new Float32Array(384 * 4);
  ops.forEach((op, o) => { for (let r = 0; r < 3; r++) { opsArr.set([op.R[r * 3], op.R[r * 3 + 1], op.R[r * 3 + 2], op.t[r]], (4 * o + r) * 4); } });
  const opsBuf = buf(opsArr, U.UNIFORM);
  const hklArr = new Float32Array(4 * N);
  for (let r = 0; r < N; r++) hklArr.set([data.hkl[3 * r], data.hkl[3 * r + 1], data.hkl[3 * r + 2], data.s2[r]], 4 * r);
  const hklBuf = buf(hklArr, U.STORAGE);
  const fe64 = RF.elementTable(data, elements);
  const feBuf = buf(Float32Array.from(fe64), U.STORAGE);
  const MT = root.MR.M3.T(data.cell.M);
  const mk = (code) => device.createComputePipeline({ layout: 'auto', compute: { module: device.createShaderModule({ code }), entryPoint: 'main' } });
  const pipeF = mk(WGSL_FCALC), pipeG = mk(WGSL_GRAD);
  let na = 0, a0 = null, a1 = null, a2 = null;
  const outF = device.createBuffer({ size: align(8 * N), usage: U.STORAGE | U.COPY_SRC });
  const gBuf = device.createBuffer({ size: align(8 * N), usage: U.STORAGE | U.COPY_DST });
  let outG = null;
  function params(off, count, natoms) {
    const ab = new ArrayBuffer(80), u = new Uint32Array(ab), f = new Float32Array(ab);
    u[0] = N; u[1] = natoms; u[2] = nops; u[3] = nel; u[4] = off; u[5] = count;
    f.set([MT[0], MT[1], MT[2], 0, MT[3], MT[4], MT[5], 0, MT[6], MT[7], MT[8], 0], 8);
    const b = device.createBuffer({ size: 80, usage: U.UNIFORM | U.COPY_DST });
    device.queue.writeBuffer(b, 0, ab);
    return b;
  }
  function upload(frac, Ua, occ, aniso) {
    const n = occ.length;
    if (n !== na) {
      [a0, a1, a2].forEach((b) => b && b.destroy()); if (outG) outG.destroy();
      na = n;
      a0 = device.createBuffer({ size: align(16 * n), usage: U.STORAGE | U.COPY_DST });
      a1 = device.createBuffer({ size: align(16 * n), usage: U.STORAGE | U.COPY_DST });
      a2 = device.createBuffer({ size: align(16 * n), usage: U.STORAGE | U.COPY_DST });
      outG = device.createBuffer({ size: align(48 * n), usage: U.STORAGE | U.COPY_SRC });
    }
    const x0 = new Float32Array(4 * n), x1 = new Float32Array(4 * n), x2 = new Float32Array(4 * n);
    for (let i = 0; i < n; i++) {
      // wrap fractional coordinates into [0,1) to keep f32 phases accurate
      x0[4 * i] = frac[3 * i] - Math.floor(frac[3 * i]); x0[4 * i + 1] = frac[3 * i + 1] - Math.floor(frac[3 * i + 1]); x0[4 * i + 2] = frac[3 * i + 2] - Math.floor(frac[3 * i + 2]);
      x0[4 * i + 3] = occ[i];
      x1[4 * i] = Ua[6 * i]; x1[4 * i + 1] = Ua[6 * i + 1]; x1[4 * i + 2] = Ua[6 * i + 2]; x1[4 * i + 3] = Ua[6 * i + 3];
      x2[4 * i] = Ua[6 * i + 4]; x2[4 * i + 1] = Ua[6 * i + 5]; x2[4 * i + 2] = elIdx[i]; x2[4 * i + 3] = aniso[i];
    }
    device.queue.writeBuffer(a0, 0, x0); device.queue.writeBuffer(a1, 0, x1); device.queue.writeBuffer(a2, 0, x2);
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
  async function readback(b, bytes) {
    const rb = device.createBuffer({ size: align(bytes), usage: U.MAP_READ | U.COPY_DST });
    const enc = device.createCommandEncoder();
    enc.copyBufferToBuffer(b, 0, rb, 0, align(bytes));
    device.queue.submit([enc.finish()]);
    await rb.mapAsync(GPUMapMode.READ);
    const out = new Float32Array(rb.getMappedRange().slice(0, bytes));
    rb.unmap(); rb.destroy();
    if (errors.length) throw new Error('WebGPU: ' + errors.join('; '));
    if (lost) throw new Error('The GPU device was lost during the calculation.');
    return out;
  }
  // work per dispatch kept moderate to avoid driver timeouts
  const budget = 1.5e8;
  return {
    name: 'WebGPU', adapterName: dev.adapterName, device,
    async fcalc(frac, Ua, occ, aniso) {
      upload(frac, Ua, occ, aniso);
      const per = Math.max(1, na * nops);
      const chunk = Math.max(64, Math.floor(budget / per / 64) * 64);
      const unis = [];
      for (let off = 0; off < N; off += chunk) {
        const cnt = Math.min(chunk, N - off);
        const uni = params(off, cnt, na); unis.push(uni);
        dispatch(pipeF, uni, [opsBuf, hklBuf, a0, a1, a2, feBuf, outF], Math.ceil(cnt / 64));
        if (unis.length % 8 === 0) await device.queue.onSubmittedWorkDone();
      }
      const f = await readback(outF, 8 * N);
      unis.forEach((b) => b.destroy());
      return Float64Array.from(f);
    },
    async gradient(frac, Ua, occ, aniso, G) {
      upload(frac, Ua, occ, aniso);
      device.queue.writeBuffer(gBuf, 0, Float32Array.from(G));
      const per = Math.max(1, N * nops);
      const chunk = Math.max(1, Math.floor(budget / per));
      const unis = [];
      for (let off = 0; off < na; off += chunk) {
        const cnt = Math.min(chunk, na - off);
        const uni = params(off, cnt, na); unis.push(uni);
        dispatch(pipeG, uni, [opsBuf, hklBuf, a0, a1, a2, feBuf, gBuf, outG], cnt);
        if (unis.length % 8 === 0) await device.queue.onSubmittedWorkDone();
      }
      const o = await readback(outG, 48 * na);
      unis.forEach((b) => b.destroy());
      const gx = new Float64Array(3 * na), gU = new Float64Array(6 * na), go = new Float64Array(na);
      for (let i = 0; i < na; i++) {
        gx[3 * i] = o[12 * i]; gx[3 * i + 1] = o[12 * i + 1]; gx[3 * i + 2] = o[12 * i + 2]; go[i] = o[12 * i + 3];
        gU[6 * i] = o[12 * i + 4]; gU[6 * i + 1] = o[12 * i + 5]; gU[6 * i + 2] = o[12 * i + 6]; gU[6 * i + 3] = o[12 * i + 7];
        gU[6 * i + 4] = o[12 * i + 8]; gU[6 * i + 5] = o[12 * i + 9];
      }
      return { gx, gU, go };
    },
    destroy() { [opsBuf, hklBuf, feBuf, outF, gBuf, a0, a1, a2, outG].forEach((b) => b && b.destroy()); },
  };
}

RF.requestGPU = requestDevice;
RF.makeGPU = makeGPU;
RF.WGSL = { WGSL_FCALC, WGSL_GRAD };
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — L-BFGS minimiser with backtracking (Armijo) line search and a per-variable shift cap. */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});

/* f(x, g) → value; fills g. async allowed. opts: {maxIter, m, maxShift, project(x) → bool changed, onIter, shouldStop} */
async function lbfgs(f, x0, opts = {}) {
  const n = x0.length, m = opts.m || 8, maxIter = opts.maxIter || 25;
  const maxShift = opts.maxShift || Infinity;
  const x = Float64Array.from(x0);
  let g = new Float64Array(n);
  let fx = await f(x, g);
  const S = [], Y = [], RHO = [];
  let nEval = 1, it = 0, status = 'max-iter';
  const fStart = fx;
  const dot = (a, b) => { let s = 0; for (let i = 0; i < n; i++) s += a[i] * b[i]; return s; };
  let gamma = 1;
  for (it = 0; it < maxIter; it++) {
    if (opts.shouldStop && opts.shouldStop()) { status = 'stopped'; break; }
    // two-loop recursion: d = -H g
    const q = Float64Array.from(g);
    const al = new Array(S.length);
    for (let k = S.length - 1; k >= 0; k--) { al[k] = RHO[k] * dot(S[k], q); const y = Y[k]; for (let i = 0; i < n; i++) q[i] -= al[k] * y[i]; }
    for (let i = 0; i < n; i++) q[i] *= gamma;
    for (let k = 0; k < S.length; k++) { const b = RHO[k] * dot(Y[k], q); const s = S[k]; for (let i = 0; i < n; i++) q[i] += s[i] * (al[k] - b); }
    const d = q; for (let i = 0; i < n; i++) d[i] = -d[i];
    let gd = dot(g, d);
    if (!(gd < 0)) { // not a descent direction: restart with steepest descent
      S.length = Y.length = RHO.length = 0;
      for (let i = 0; i < n; i++) d[i] = -g[i];
      gd = dot(g, d);
      gamma = 1;
    }
    // initial step: 1 for quasi-Newton, scaled on the first iteration; cap the largest shift
    let step = 1;
    if (S.length === 0) { let gn = Math.sqrt(dot(g, g)); step = gn > 0 ? Math.min(1, (opts.firstStep || 0.1) / (gn / Math.sqrt(n))) : 1; }
    let dmax = 0; for (let i = 0; i < n; i++) dmax = Math.max(dmax, Math.abs(d[i]));
    if (dmax * step > maxShift) step = maxShift / dmax;
    let accepted = false, fn = 0;
    const xn = new Float64Array(n), gn2 = new Float64Array(n);
    for (let ls = 0; ls < 12; ls++) {
      for (let i = 0; i < n; i++) xn[i] = x[i] + step * d[i];
      if (opts.project) opts.project(xn);
      gn2.fill(0);
      fn = await f(xn, gn2); nEval++;
      if (isFinite(fn) && fn <= fx + 1e-4 * step * gd) { accepted = true; break; }
      step *= 0.35;
    }
    if (!accepted) { status = 'line-search'; break; }
    const s = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) { s[i] = xn[i] - x[i]; y[i] = gn2[i] - g[i]; }
    const sy = dot(s, y);
    x.set(xn); const fPrev = fx; fx = fn; g = Float64Array.from(gn2);
    if (sy > 1e-12 * Math.sqrt(dot(s, s) * dot(y, y))) {
      S.push(s); Y.push(y); RHO.push(1 / sy);
      if (S.length > m) { S.shift(); Y.shift(); RHO.shift(); }
      gamma = sy / dot(y, y);
    }
    if (opts.onIter) await opts.onIter(it, fx);
    if (Math.abs(fPrev - fx) < (opts.ftol || 1e-7) * Math.max(1, Math.abs(fx))) { status = 'converged'; it++; break; }
  }
  return { x, f: fx, f0: fStart, iterations: it, evaluations: nEval, status };
}

RF.lbfgs = lbfgs;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — ordered solvent: water picking, validation and pruning.
 *
 * Validation by half-set cross-validation (keeps the R-free set untouched):
 *   the work reflections are split in two halves, A and B. Candidate waters are picked in the
 *   mFo−DFc map computed from half A only and must then improve the maximum-likelihood target on
 *   half B, which played no part in finding them (and vice versa). A candidate passes only if
 *   (1) the density test on its picking half, (2) the hydrogen-bond / clash geometry and
 *   (3) the likelihood gain on the independent half all agree. Existing waters are pruned with
 *   work-set maps (2mFo−DFc, mFo−DFc), B-factor and contact criteria. The free set is never used
 *   for any decision, so R-free stays an honest judge of the whole procedure. */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});
const MR = root.MR;
const TAU = 2 * Math.PI;

function halfOf(h, k, l) { return RF.hashFlag(h * 31 + 7, k * 17 + 3, l * 13 + 5, 2); }

// ------------------------------------------------------------------ maps
function synthMap(data, F, P, rate) {
  const n = data.n;
  const h = new Int32Array(n), k = new Int32Array(n), l = new Int32Array(n);
  for (let r = 0; r < n; r++) { h[r] = data.hkl[3 * r]; k[r] = data.hkl[3 * r + 1]; l[r] = data.hkl[3 * r + 2]; }
  const syn = root.DVFFT.synthesize({ h, k, l, F: Float32Array.from(F), phi: Float32Array.from(P), cell: data.cell.params, symops: data.ops, dmin: data.dmin, rate: rate || 3, maxPoints: 12e6 });
  const rho = syn.data, N = syn.N, NT = rho.length;
  let s = 0, s2 = 0; for (let i = 0; i < NT; i++) { s += rho[i]; s2 += rho[i] * rho[i]; }
  const mean = s / NT, sd = Math.sqrt(Math.max(1e-30, s2 / NT - mean * mean));
  return { rho, N, mean, sd };
}
function mapValue(map, frac) { // trilinear, in σ units
  const N = map.N;
  const f = [0, 1, 2].map((a) => { const v = frac[a] * N[a]; return v - Math.floor(v / N[a]) * N[a]; });
  const i0 = f.map(Math.floor), d = f.map((v, a) => v - i0[a]);
  let val = 0;
  for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) for (let c = 0; c < 2; c++) {
    const w = (a ? d[0] : 1 - d[0]) * (b ? d[1] : 1 - d[1]) * (c ? d[2] : 1 - d[2]);
    val += w * map.rho[((i0[0] + a) % N[0]) + N[0] * (((i0[1] + b) % N[1]) + N[1] * ((i0[2] + c) % N[2]))];
  }
  return (val - map.mean) / map.sd;
}
/* coefficients restricted to a reflection subset (sel[r] = 1): difference mFo−DFc on the subset, 0 elsewhere;
   2mFo−DFc on the subset, D·Fmodel elsewhere (no observation information leaks from outside the subset) */
function subsetCoefficients(data, Fmod, ab, sel) {
  const n = data.n;
  const F2 = new Float64Array(n), P2 = new Float64Array(n), Fd = new Float64Array(n), Pd = new Float64Array(n);
  for (let r = 0; r < n; r++) {
    const fm = Math.hypot(Fmod[2 * r], Fmod[2 * r + 1]);
    const ph = Math.atan2(Fmod[2 * r + 1], Fmod[2 * r]) * 180 / Math.PI;
    const D = ab.alpha[r];
    if (!sel[r]) { F2[r] = D * fm; P2[r] = ph; Fd[r] = 0; Pd[r] = ph; continue; }
    const t = RF.mlTerm(data.F[r], data.sF[r], fm, data.eps[r], data.centric[r], ab.alpha[r], ab.beta[r]);
    const m = t[4];
    const f2 = data.centric[r] ? m * data.F[r] : 2 * m * data.F[r] - D * fm;
    const fd = m * data.F[r] - D * fm;
    F2[r] = Math.abs(f2); P2[r] = f2 < 0 ? ph + 180 : ph;
    Fd[r] = Math.abs(fd); Pd[r] = fd < 0 ? ph + 180 : ph;
  }
  return { F2, P2, Fd, Pd };
}

// ------------------------------------------------------------------ neighbourhood with crystal symmetry
function environment(store, cell, ops, pad = 7) {
  const n = store.n, x = store.xyz, M = cell.M, O = cell.O;
  let lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (let i = 0; i < n; i++) for (let a = 0; a < 3; a++) { lo[a] = Math.min(lo[a], x[3 * i + a]); hi[a] = Math.max(hi[a], x[3 * i + a]); }
  lo = lo.map((v) => v - pad); hi = hi.map((v) => v + pad);
  const cs = 3.6;
  const hash = new Map(), pts = [];
  const key = (p) => (Math.floor(p[0] / cs) + 1024) * 4194304 + (Math.floor(p[1] / cs) + 1024) * 2048 + (Math.floor(p[2] / cs) + 1024);
  const add = (p, i, image) => { const k = key(p); let l = hash.get(k); if (!l) { l = []; hash.set(k, l); } l.push(pts.length); pts.push({ p, i, image }); };
  const ext = [0, 1, 2].map((a) => Math.ceil((hi[a] - lo[a]) / cell.params[a]) + 1);
  for (let i = 0; i < n; i++) {
    const p = [x[3 * i], x[3 * i + 1], x[3 * i + 2]];
    const f = [M[0] * p[0] + M[1] * p[1] + M[2] * p[2], M[3] * p[0] + M[4] * p[1] + M[5] * p[2], M[6] * p[0] + M[7] * p[1] + M[8] * p[2]];
    ops.forEach((op, k) => {
      const g = [0, 1, 2].map((r) => op.R[r * 3] * f[0] + op.R[r * 3 + 1] * f[1] + op.R[r * 3 + 2] * f[2] + op.t[r]);
      for (let a = -ext[0]; a <= ext[0]; a++) for (let b = -ext[1]; b <= ext[1]; b++) for (let c = -ext[2]; c <= ext[2]; c++) {
        const h = [g[0] + a, g[1] + b, g[2] + c];
        const q = [O[0] * h[0] + O[1] * h[1] + O[2] * h[2], O[3] * h[0] + O[4] * h[1] + O[5] * h[2], O[6] * h[0] + O[7] * h[1] + O[8] * h[2]];
        if (q[0] < lo[0] || q[1] < lo[1] || q[2] < lo[2] || q[0] > hi[0] || q[1] > hi[1] || q[2] > hi[2]) continue;
        const identity = k === 0 && a === 0 && b === 0 && c === 0;
        add(q, i, !identity);
      }
    });
  }
  function query(p, r, cb) {
    const g = [0, 1, 2].map((a) => Math.floor(p[a] / cs));
    const span = Math.ceil(r / cs);
    for (let a = -span; a <= span; a++) for (let b = -span; b <= span; b++) for (let c = -span; c <= span; c++) {
      const l = hash.get((g[0] + a + 1024) * 4194304 + (g[1] + b + 1024) * 2048 + (g[2] + c + 1024));
      if (!l) continue;
      for (const id of l) { const e = pts[id]; const d = Math.hypot(e.p[0] - p[0], e.p[1] - p[1], e.p[2] - p[2]); if (d <= r) cb(e, d); }
    }
  }
  // atoms of the model itself (no images) for mapping peaks next to the model
  const own = new Map();
  for (let i = 0; i < n; i++) { const p = [x[3 * i], x[3 * i + 1], x[3 * i + 2]]; const k = key(p); let l = own.get(k); if (!l) { l = []; own.set(k, l); } l.push(i); }
  function nearestOwn(p, r) {
    const g = [0, 1, 2].map((a) => Math.floor(p[a] / cs));
    let best = Infinity;
    for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) for (let c = -1; c <= 1; c++) {
      const l = own.get((g[0] + a + 1024) * 4194304 + (g[1] + b + 1024) * 2048 + (g[2] + c + 1024));
      if (!l) continue;
      for (const i of l) best = Math.min(best, Math.hypot(x[3 * i] - p[0], x[3 * i + 1] - p[1], x[3 * i + 2] - p[2]));
    }
    return best <= r ? best : Infinity;
  }
  let cx = 0, cy = 0, cz = 0; for (let i = 0; i < n; i++) { cx += x[3 * i]; cy += x[3 * i + 1]; cz += x[3 * i + 2]; }
  cx /= n; cy /= n; cz /= n;
  const cfrac = [M[0] * cx + M[1] * cy + M[2] * cz, M[3] * cx + M[4] * cy + M[5] * cz, M[6] * cx + M[7] * cy + M[8] * cz];
  return { query, nearestOwn, lo, hi, ext, cfrac };
}

// ------------------------------------------------------------------ peak search
function findPeaks(map, minSigma, maxN) {
  const { rho, N, mean, sd } = map;
  const t = mean + minSigma * sd;
  const out = [];
  const idx = (i, j, k) => (((i % N[0]) + N[0]) % N[0]) + N[0] * ((((j % N[1]) + N[1]) % N[1]) + N[1] * (((k % N[2]) + N[2]) % N[2]));
  for (let k = 0; k < N[2]; k++) for (let j = 0; j < N[1]; j++) for (let i = 0; i < N[0]; i++) {
    const v = rho[i + N[0] * (j + N[1] * k)];
    if (v < t) continue;
    let isMax = true;
    for (let c = -1; c <= 1 && isMax; c++) for (let b = -1; b <= 1 && isMax; b++) for (let a = -1; a <= 1; a++) {
      if (!a && !b && !c) continue;
      if (rho[idx(i + a, j + b, k + c)] > v) { isMax = false; break; }
    }
    if (!isMax) continue;
    // sub-voxel position by a parabola along each axis
    const off = [0, 0, 0];
    const nb = [[rho[idx(i - 1, j, k)], rho[idx(i + 1, j, k)]], [rho[idx(i, j - 1, k)], rho[idx(i, j + 1, k)]], [rho[idx(i, j, k - 1)], rho[idx(i, j, k + 1)]]];
    for (let a = 0; a < 3; a++) { const [m, p] = nb[a]; const den = m - 2 * v + p; off[a] = den < 0 ? Math.max(-0.5, Math.min(0.5, 0.5 * (m - p) / den)) : 0; }
    out.push({ frac: [(i + off[0]) / N[0], (j + off[1]) / N[1], (k + off[2]) / N[2]], sigma: (v - mean) / sd });
  }
  out.sort((a, b) => b.sigma - a.sigma);
  return out.slice(0, maxN);
}

// ------------------------------------------------------------------ likelihood gain of one extra water on a reflection subset
function waterDeltaL(data, Fmod, sc, ab, sel, posCart, B, fO) {
  const M = data.cell.M;
  const f = [M[0] * posCart[0] + M[1] * posCart[1] + M[2] * posCart[2], M[3] * posCart[0] + M[4] * posCart[1] + M[5] * posCart[2], M[6] * posCart[0] + M[7] * posCart[1] + M[8] * posCart[2]];
  const ops = data.ops;
  const xs = ops.map((op) => [0, 1, 2].map((r) => op.R[r * 3] * f[0] + op.R[r * 3 + 1] * f[1] + op.R[r * 3 + 2] * f[2] + op.t[r]));
  let dL = 0;
  for (let r = 0; r < data.n; r++) {
    if (!sel[r]) continue;
    const h = data.hkl[3 * r], k = data.hkl[3 * r + 1], l = data.hkl[3 * r + 2];
    let re = 0, im = 0;
    for (const x of xs) { const ph = TAU * (h * x[0] + k * x[1] + l * x[2]); re += Math.cos(ph); im += Math.sin(ph); }
    const w = sc.kTot[r] * fO[r] * Math.exp(-B * data.s2[r] / 4);
    const fr0 = Fmod[2 * r], fi0 = Fmod[2 * r + 1];
    const fm0 = Math.hypot(fr0, fi0), fm1 = Math.hypot(fr0 + w * re, fi0 + w * im);
    const t0 = RF.mlTerm(data.F[r], data.sF[r], fm0, data.eps[r], data.centric[r], ab.alpha[r], ab.beta[r]);
    const t1 = RF.mlTerm(data.F[r], data.sF[r], fm1, data.eps[r], data.centric[r], ab.alpha[r], ab.beta[r]);
    dL += t1[0] - t0[0];
  }
  return dL;
}


// ------------------------------------------------------------------ likelihood gain of one extra water, in parallel over a pool of workers
/* The cross-validation of every candidate water evaluates the likelihood of ~half the reflections with and without the
 * water (data.n/2 reflections × symmetry copies × two mlTerm calls); with 2000–3000 candidates a cycle this was 70–100 s
 * of single-thread JavaScript and ~80% of a refinement's wall time. The candidates are independent, so they are
 * shared out over one worker per core; each worker gets a copy of the reflection arrays once per call. */
const WATER_WORKER_SRC = `
function logI0(x) {
  const ax = Math.abs(x);
  if (ax < 3.75) {
    const t = (x / 3.75) ** 2;
    return Math.log(1 + t * (3.5156229 + t * (3.0899424 + t * (1.2067492 + t * (0.2659732 + t * (0.0360768 + t * 0.0045813))))));
  }
  const u = 3.75 / ax;
  return ax - 0.5 * Math.log(ax) + Math.log(0.39894228 + u * (0.01328592 + u * (0.00225319 + u * (-0.00157565 + u * (0.00916281 + u * (-0.02057706 + u * (0.02635537 + u * (-0.01647633 + u * 0.00392377))))))));
}
function logcosh(x) { const a = Math.abs(x); return a + Math.log1p(Math.exp(-2 * a)) - Math.LN2; }
function mlL(Fo, sF, Fm, eps, centric, a, b) {
  if (centric) { const S = eps * b + sF * sF; const Y = a * Fo * Fm / S; return 0.5 * Math.log(Math.PI * S / 2) + (Fo * Fo + a * a * Fm * Fm) / (2 * S) - logcosh(Y); }
  const S = eps * b + 2 * sF * sF; const X = 2 * a * Fo * Fm / S;
  return Math.log(S) - Math.log(2 * Fo) + (Fo * Fo + a * a * Fm * Fm) / S - logI0(X);
}
let D = null;
self.onmessage = (ev) => {
  const m = ev.data;
  if (m.type === 'init') { D = m; self.postMessage({ type: 'ready' }); return; }
  const TAU = 2 * Math.PI, n = D.n, out = new Float64Array(m.cand.length / 5);
  for (let c = 0; c < out.length; c++) {
    const f0 = m.cand[5 * c], f1 = m.cand[5 * c + 1], f2 = m.cand[5 * c + 2], B = m.cand[5 * c + 3], fold = m.cand[5 * c + 4];
    const sel = fold === 0 ? D.half1 : D.half0; // the half that did not see the candidate
    const nops = D.opsR.length / 9, xs = new Float64Array(3 * nops);
    for (let k = 0; k < nops; k++) for (let r = 0; r < 3; r++) xs[3 * k + r] = D.opsR[9 * k + 3 * r] * f0 + D.opsR[9 * k + 3 * r + 1] * f1 + D.opsR[9 * k + 3 * r + 2] * f2 + D.opsT[3 * k + r];
    let dL = 0;
    for (let r = 0; r < n; r++) {
      if (!sel[r]) continue;
      const h = D.hkl[3 * r], k = D.hkl[3 * r + 1], l = D.hkl[3 * r + 2];
      let re = 0, im = 0;
      for (let q = 0; q < nops; q++) { const ph = TAU * (h * xs[3 * q] + k * xs[3 * q + 1] + l * xs[3 * q + 2]); re += Math.cos(ph); im += Math.sin(ph); }
      const w = D.kTot[r] * D.fO[r] * Math.exp(-B * D.s2[r] / 4);
      const fr0 = D.Fmod[2 * r], fi0 = D.Fmod[2 * r + 1];
      const fm0 = Math.hypot(fr0, fi0), fm1 = Math.hypot(fr0 + w * re, fi0 + w * im);
      dL += mlL(D.F[r], D.sF[r], fm1, D.eps[r], D.centric[r], D.alpha[r], D.beta[r]) - mlL(D.F[r], D.sF[r], fm0, D.eps[r], D.centric[r], D.alpha[r], D.beta[r]);
    }
    out[c] = dL;
  }
  self.postMessage({ type: 'done', id: m.id, out }, [out.buffer]);
};`;
let waterPool = null;
function getWaterPool() {
  if (waterPool) return waterPool;
  if (typeof Worker === 'undefined' || typeof Blob === 'undefined' || typeof URL === 'undefined' || !URL.createObjectURL) return null;
  const cores = (typeof navigator !== 'undefined' && navigator.hardwareConcurrency) || 4;
  const nW = Math.max(1, Math.min(16, cores - 1));
  try {
    const url = URL.createObjectURL(new Blob([WATER_WORKER_SRC], { type: 'text/javascript' }));
    const workers = []; for (let i = 0; i < nW; i++) workers.push(new Worker(url));
    waterPool = { workers, n: nW };
  } catch (e) { waterPool = null; }
  return waterPool;
}
RF.waterPoolSize = () => { const p = getWaterPool(); return p ? p.n : 0; };
function waterInitMsg(data, Fmod, sc, ab, half, fO) {
  const n = data.n, ops = data.ops;
  const opsR = new Float64Array(9 * ops.length), opsT = new Float64Array(3 * ops.length);
  ops.forEach((op, k) => { for (let i = 0; i < 9; i++) opsR[9 * k + i] = op.R[i]; for (let i = 0; i < 3; i++) opsT[3 * k + i] = op.t[i]; });
  const F64 = (a) => Float64Array.from(a), U8 = (a) => Uint8Array.from(a);
  return { type: 'init', n, hkl: Int32Array.from(data.hkl), F: F64(data.F), sF: F64(data.sF), eps: F64(data.eps), centric: U8(data.centric), s2: F64(data.s2),
    alpha: F64(ab.alpha), beta: F64(ab.beta), kTot: F64(sc.kTot), Fmod: F64(Fmod), fO: F64(fO), half0: U8(half[0]), half1: U8(half[1]), opsR, opsT };
}
/* cands: [{pos (Å), B, fold}] → Float64Array of dL in the same order. Serial fallback when workers are unavailable. */
async function waterDeltaLAll(data, Fmod, sc, ab, half, fO, cands) {
  const out = new Float64Array(cands.length);
  if (!cands.length) return out;
  const pool = getWaterPool();
  if (!pool || cands.length < 8 || RF.noWaterPool) { for (let i = 0; i < cands.length; i++) out[i] = waterDeltaL(data, Fmod, sc, ab, half[1 - cands[i].fold], cands[i].pos, cands[i].B, fO); return out; }
  const M = data.cell.M;
  const packed = new Float64Array(5 * cands.length);
  cands.forEach((c, i) => { const p = c.pos; packed[5 * i] = M[0] * p[0] + M[1] * p[1] + M[2] * p[2]; packed[5 * i + 1] = M[3] * p[0] + M[4] * p[1] + M[5] * p[2]; packed[5 * i + 2] = M[6] * p[0] + M[7] * p[1] + M[8] * p[2]; packed[5 * i + 3] = c.B; packed[5 * i + 4] = c.fold; });
  const init = waterInitMsg(data, Fmod, sc, ab, half, fO);
  const nW = Math.min(pool.n, Math.ceil(cands.length / 8));
  const chunk = Math.ceil(cands.length / nW);
  const jobs = [];
  for (let w = 0; w < nW; w++) {
    const lo = w * chunk, hi = Math.min(cands.length, lo + chunk); if (lo >= hi) break;
    const worker = pool.workers[w];
    jobs.push(new Promise((resolve, reject) => {
      const onMsg = (ev) => { const m = ev.data; if (m.type === 'ready') { worker.postMessage({ type: 'run', id: w, cand: packed.slice(5 * lo, 5 * hi) }); return; } worker.removeEventListener('message', onMsg); worker.removeEventListener('error', onErr); out.set(m.out, lo); resolve(); };
      const onErr = (e) => { worker.removeEventListener('message', onMsg); worker.removeEventListener('error', onErr); reject(e.error || new Error(e.message || 'water worker failed')); };
      worker.addEventListener('message', onMsg); worker.addEventListener('error', onErr);
      worker.postMessage(init);
    }));
  }
  try { await Promise.all(jobs); }
  catch (e) { // a worker failed: compute serially
    for (let i = 0; i < cands.length; i++) out[i] = waterDeltaL(data, Fmod, sc, ab, half[1 - cands[i].fold], cands[i].pos, cands[i].B, fO);
  }
  return out;
}

const POLAR = new Set(['N', 'O']);
const METALS = new Set(['NA', 'MG', 'K', 'CA', 'MN', 'FE', 'CO', 'NI', 'CU', 'ZN', 'CD', 'LI', 'SR', 'BA', 'CS', 'RB']);

/* Main entry. ctx: {data, store, S:{Fmod, sc, ab}, add (bool), log}
 * returns {atoms (new list for buildStore), removed:[{label, reasons}], added:[{label, pos, sigma, dL, B, partners, folds}], flagged:[...], stats} */
async function updateWaters(ctx) {
  const { data, store, S } = ctx;
  const log = ctx.log || (() => {});
  const cell = data.cell, ops = data.ops, M = cell.M, O = cell.O;
  const t0 = Date.now();
  const isWater = (i) => RF.WATERS.has(store.atoms[i].resName);
  const env = environment(store, cell, ops);
  // reflection subsets
  const n = data.n;
  const half = [new Uint8Array(n), new Uint8Array(n)], work = new Uint8Array(n);
  for (let r = 0; r < n; r++) {
    if (data.free[r]) continue;
    work[r] = 1;
    half[halfOf(data.hkl[3 * r], data.hkl[3 * r + 1], data.hkl[3 * r + 2])][r] = 1;
  }
  // protein B statistics
  const bProt = [];
  for (let i = 0; i < store.n; i++) if (!isWater(i)) bProt.push(RF.bIso(store.U, i));
  bProt.sort((a, b) => a - b);
  const bMed = bProt[Math.floor(bProt.length / 2)] || 20;
  const bMax = Math.max(80, 3 * bMed);

  // ---- 1. prune existing waters with work-set maps
  const wc = subsetCoefficients(data, S.Fmod, S.ab, work);
  const map2 = synthMap(data, wc.F2, wc.P2), mapD = synthMap(data, wc.Fd, wc.Pd);
  const removed = [], kept = [];
  const keep = new Uint8Array(store.n).fill(1);
  for (let i = 0; i < store.n; i++) {
    if (!isWater(i)) continue;
    const p = [store.xyz[3 * i], store.xyz[3 * i + 1], store.xyz[3 * i + 2]];
    const fr = [M[0] * p[0] + M[1] * p[1] + M[2] * p[2], M[3] * p[0] + M[4] * p[1] + M[5] * p[2], M[6] * p[0] + M[7] * p[1] + M[8] * p[2]];
    const r2 = mapValue(map2, fr), rd = mapValue(mapD, fr), B = RF.bIso(store.U, i);
    let partners = 0, dmin = Infinity, metal = false;
    env.query(p, 3.4, (e, d) => {
      if (e.i === i && !e.image) return;
      if (e.i === i && d < 0.5) return;
      if (!keep[e.i]) return;
      dmin = Math.min(dmin, d);
      const el = store.atoms[e.i].element;
      if (METALS.has(el)) metal = true;
      if ((POLAR.has(el) || METALS.has(el)) && d >= 2.3) partners++;
    });
    const reasons = [];
    if (r2 < 1.0) reasons.push(`2mFo−DFc ${r2.toFixed(1)}σ`);
    if (rd < -3.5) reasons.push(`mFo−DFc ${rd.toFixed(1)}σ`);
    if (B > bMax) reasons.push(`B ${B.toFixed(0)} Å²`);
    if (!partners) reasons.push('no H-bond partner within 3.4 Å');
    if (dmin < (metal ? 1.9 : 2.2)) reasons.push(`clash ${dmin.toFixed(2)} Å`);
    if (reasons.length) {
      const a = store.atoms[i];
      // a water from the input model (placed by hand or validated earlier) goes only for a clear error:
      // a real clash, or no density at all together with a negative difference peak
      if (ctx.protect && ctx.protect.has(a.chain + '|' + a.resSeq + '|' + (a.iCode || ' '))) {
        const hard = dmin < (metal ? 1.7 : 2.0) || (r2 < 0.5 && rd < -3.0);
        if (!hard) { kept.push({ label: `HOH ${a.chain}${a.resSeq}`, reasons }); continue; }
      }
      keep[i] = 0;
      removed.push({ label: `HOH ${a.chain}${a.resSeq}`, reasons });
    }
  }

  // ---- 2. pick and cross-validate new waters
  const added = [], flagged = [];
  const stats = { candidates: 0, density: 0, geometry: 0, crossValidated: 0, bothHalves: 0 };
  if (ctx.add) {
    const fO = new Float64Array(n);
    for (let r = 0; r < n; r++) fO[r] = RF.formFactor('O', data.s2[r]);
    const cands = [];
    for (let fold = 0; fold < 2; fold++) {
      const sel = half[fold], other = half[1 - fold];
      const c = subsetCoefficients(data, S.Fmod, S.ab, sel);
      const mD = synthMap(data, c.Fd, c.Pd), m2 = synthMap(data, c.F2, c.P2);
      const peaks = findPeaks(mD, ctx.peakSigma || 2.5, 4000) /* 2.5σ in a half map ≈ 3.5σ in the full map; calibrated on Fragalysis Mpro and Zika NS2B-NS3 structures */;
      stats.candidates += peaks.length;
      for (const pk of peaks) {
        // the symmetry copy that sits next to the model
        let best = null;
        for (const op of ops) {
          const g = [0, 1, 2].map((r) => op.R[r * 3] * pk.frac[0] + op.R[r * 3 + 1] * pk.frac[1] + op.R[r * 3 + 2] * pk.frac[2] + op.t[r]);
          const s0 = [0, 1, 2].map((r) => Math.round(env.cfrac[r] - g[r]));
          for (let a = s0[0] - 1; a <= s0[0] + 1; a++) for (let b = s0[1] - 1; b <= s0[1] + 1; b++) for (let cc = s0[2] - 1; cc <= s0[2] + 1; cc++) {
            const h = [g[0] + a, g[1] + b, g[2] + cc];
            const q = [O[0] * h[0] + O[1] * h[1] + O[2] * h[2], O[3] * h[0] + O[4] * h[1] + O[5] * h[2], O[6] * h[0] + O[7] * h[1] + O[8] * h[2]];
            if (q[0] < env.lo[0] || q[1] < env.lo[1] || q[2] < env.lo[2] || q[0] > env.hi[0] || q[1] > env.hi[1] || q[2] > env.hi[2]) continue;
            const d = env.nearestOwn(q, 3.6);
            if (d < Infinity && (!best || d < best.d)) best = { q, d };
          }
        }
        if (!best) { if (ctx.onCandidate) ctx.onCandidate(null, pk.sigma, fold, 'far from the model'); continue; }
        const p = best.q;
        const tr = ctx.onCandidate ? (m) => ctx.onCandidate(p, pk.sigma, fold, m) : ctx.trace && Math.hypot(p[0] - ctx.trace[0], p[1] - ctx.trace[1], p[2] - ctx.trace[2]) < 2 ? (m) => log('trace: ' + m + ' at ' + p.map((v) => v.toFixed(2)).join(' ') + ' σ ' + pk.sigma.toFixed(1)) : null;
        const fr = [M[0] * p[0] + M[1] * p[1] + M[2] * p[2], M[3] * p[0] + M[4] * p[1] + M[5] * p[2], M[6] * p[0] + M[7] * p[1] + M[8] * p[2]];
        // (1) density on the picking half: a sharp difference peak with matching 2mFo−DFc
        const rho2 = mapValue(m2, fr);
        if (ctx.onRho) ctx.onRho(p, pk.sigma, rho2, fold);
        if (rho2 < (ctx.rho2Min != null ? ctx.rho2Min : 0.4)) { if (tr) tr('rho2 ' + rho2.toFixed(2)); continue; }
        stats.density++;
        // (2) geometry: H-bond partner(s), no clashes; very short polar contacts suggest an ion instead
        let partners = 0, dmin = Infinity, dPolarMin = Infinity, dCmin = Infinity, bSum = 0, bN = 0, onExisting = false;
        env.query(p, 3.5, (e, d) => {
          if (!keep[e.i]) return;
          const el = store.atoms[e.i].element;
          dmin = Math.min(dmin, d);
          if (isWater(e.i) && d < 2.2) onExisting = true;
          if (POLAR.has(el)) { dPolarMin = Math.min(dPolarMin, d); if (d >= 2.45 && d <= 3.4) partners++; }
          else dCmin = Math.min(dCmin, d);
          if (d <= 4) { bSum += RF.bIso(store.U, e.i); bN++; }
        });
        if (onExisting) { if (tr) tr('on existing water'); continue; }
        if (dPolarMin < 2.35 && dPolarMin >= 1.9 && pk.sigma > 6 && dCmin >= 2.8) { flagged.push({ pos: p, sigma: pk.sigma, d: dPolarMin }); continue; }
        if (!partners || partners > 6 || dmin < 2.35 || dCmin < 2.9) { if (tr) tr(`geometry partners ${partners} dmin ${dmin.toFixed(2)} dC ${dCmin.toFixed(2)}`); continue; }
        stats.geometry++;
        // (3) cross-validation: the water must improve the likelihood on the half that did not see it
        const B = Math.max(10, Math.min(60, (bN ? bSum / bN : bMed) + 5));
        cands.push({ pos: p, sigma: pk.sigma, rho2, partners, B, dL: 0, fold, dmin, tr });
      }
    }
    // likelihood gains of all candidates at once, over the worker pool
    {
      const tL = Date.now();
      const dLs = await waterDeltaLAll(data, S.Fmod, S.sc, S.ab, half, fO, cands);
      cands.forEach((c, i) => { c.dL = dLs[i]; if (c.tr) c.tr(`candidate dL ${c.dL.toFixed(2)} B ${c.B.toFixed(1)}`); delete c.tr; });
      const nP = RF.waterPoolSize();
      if (cands.length) log(`  Waters: likelihood test of ${cands.length} candidates in ${((Date.now() - tL) / 1000).toFixed(1)} s${nP > 1 ? ` on ${nP} worker threads` : ''}.`);
    }
    // merge the two folds; a site found in both counts once (best likelihood gain), flagged as such
    cands.sort((a, b) => a.dL - b.dL);
    const merged = [];
    for (const c of cands) {
      const m = merged.find((x) => Math.hypot(x.pos[0] - c.pos[0], x.pos[1] - c.pos[1], x.pos[2] - c.pos[2]) < 1.2);
      if (m) { m.folds |= 1 << c.fold; m.dLsum = (m.dLsum || m.dL) + c.dL; continue; }
      merged.push(Object.assign({}, c, { folds: 1 << c.fold }));
    }
    const kappa = ctx.kappa != null ? ctx.kappa : 1.0;
    const maxAdd = Math.max(10, Math.round(1.2 * (ctx.nResidues || 100)));
    for (const c of merged) {
      if (c.dL > -kappa) continue;
      stats.crossValidated++;
      if (c.folds === 3) stats.bothHalves++;
      // spacing between new waters (and their symmetry mates)
      let ok = true;
      for (const a of added) {
        for (const op of ops) {
          const fa = [M[0] * a.pos[0] + M[1] * a.pos[1] + M[2] * a.pos[2], M[3] * a.pos[0] + M[4] * a.pos[1] + M[5] * a.pos[2], M[6] * a.pos[0] + M[7] * a.pos[1] + M[8] * a.pos[2]];
          const fc = [M[0] * c.pos[0] + M[1] * c.pos[1] + M[2] * c.pos[2], M[3] * c.pos[0] + M[4] * c.pos[1] + M[5] * c.pos[2], M[6] * c.pos[0] + M[7] * c.pos[1] + M[8] * c.pos[2]];
          const g = [0, 1, 2].map((r) => op.R[r * 3] * fa[0] + op.R[r * 3 + 1] * fa[1] + op.R[r * 3 + 2] * fa[2] + op.t[r] - fc[r]);
          const dfr = g.map((v) => v - Math.round(v));
          const d = Math.hypot(O[0] * dfr[0] + O[1] * dfr[1] + O[2] * dfr[2], O[3] * dfr[0] + O[4] * dfr[1] + O[5] * dfr[2], O[6] * dfr[0] + O[7] * dfr[1] + O[8] * dfr[2]);
          if (d < 2.45) { ok = false; break; }
        }
        if (!ok) break;
      }
      if (!ok) continue;
      added.push(c);
      if (added.length >= maxAdd) break;
    }
  }

  // ---- 3. new atom list
  const atoms = [];
  for (let i = 0; i < store.n; i++) {
    if (!keep[i]) continue;
    const a = store.atoms[i];
    atoms.push(Object.assign({}, a, { x: store.xyz[3 * i], y: store.xyz[3 * i + 1], z: store.xyz[3 * i + 2], occ: store.occ[i], b: RF.bIso(store.U, i), aniso: store.aniso[i] ? Array.from(store.U.subarray(6 * i, 6 * i + 6)) : null }));
  }
  if (added.length) {
    const used = new Set(store.atoms.map((a) => a.chain));
    const wchains = store.atoms.filter((a) => RF.WATERS.has(a.resName)).map((a) => a.chain);
    let chain = wchains.length ? wchains[wchains.length - 1] : ['W', 'S', 'X', 'Y', 'Z'].find((c) => !used.has(c)) || 'W';
    let next = 1;
    for (const a of store.atoms) if (a.chain === chain) next = Math.max(next, a.resSeq + 1);
    for (const c of added) {
      c.label = `HOH ${chain}${next}`;
      atoms.push({ het: true, serial: 0, name: 'O', rawName: ' O  ', altLoc: ' ', resName: 'HOH', chain, resSeq: next++, iCode: ' ', x: c.pos[0], y: c.pos[1], z: c.pos[2], occ: 1, b: c.B, element: 'O', charge: '', aniso: null, segId: '' });
    }
  }
  stats.seconds = (Date.now() - t0) / 1000;
  // the same peak is found in both halves and in symmetry copies: report each site once
  const flaggedU = [];
  for (const f of flagged.sort((x, y) => y.sigma - x.sigma)) if (flaggedU.every((g) => Math.hypot(g.pos[0] - f.pos[0], g.pos[1] - f.pos[1], g.pos[2] - f.pos[2]) > 1.0)) flaggedU.push(f);
  return { atoms, removed, kept, added, flagged: flaggedU, stats, nWaterBefore: store.atoms.filter((a) => RF.WATERS.has(a.resName)).length };
}

RF.updateWaters = updateWaters;
RF.waterDeltaL = waterDeltaL;
RF.waterEnvironment = environment;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — interactive model building: real-space refinement against a map with the geometry
 * restraints, side-chain building and rotamers from the restraint library, peptide flips. */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});
const MR = root.MR;
const D2R = Math.PI / 180;
const ZEL = { C: 6, N: 7, O: 8, S: 16, SE: 34, P: 15 };

// ------------------------------------------------------------------ map sampler (periodic grid, x fastest)
function mapSampler(map) { // map: {data, N:[3], cell:[6]}
  const cell = MR.makeCell(map.cell), N = map.N, d = map.data;
  let s = 0, s2 = 0; for (let i = 0; i < d.length; i++) { s += d[i]; s2 += d[i] * d[i]; }
  const mean = map.mean != null ? map.mean : s / d.length;
  const rms = map.rms != null ? map.rms : Math.sqrt(Math.max(1e-30, s2 / d.length - mean * mean));
  // idx = diag(N)·M·x  → A (3x3) maps Cartesian to grid index
  const A = [0, 1, 2].map((r) => [cell.M[r * 3] * N[r], cell.M[r * 3 + 1] * N[r], cell.M[r * 3 + 2] * N[r]]);
  const at = (i, j, k) => d[(((i % N[0]) + N[0]) % N[0]) + N[0] * ((((j % N[1]) + N[1]) % N[1]) + N[1] * (((k % N[2]) + N[2]) % N[2]))];
  // value in σ units and its Cartesian gradient
  function sample(x, y, z, grad) {
    const gx = A[0][0] * x + A[0][1] * y + A[0][2] * z, gy = A[1][0] * x + A[1][1] * y + A[1][2] * z, gz = A[2][0] * x + A[2][1] * y + A[2][2] * z;
    const i = Math.floor(gx), j = Math.floor(gy), k = Math.floor(gz);
    const fx = gx - i, fy = gy - j, fz = gz - k;
    const c000 = at(i, j, k), c100 = at(i + 1, j, k), c010 = at(i, j + 1, k), c110 = at(i + 1, j + 1, k);
    const c001 = at(i, j, k + 1), c101 = at(i + 1, j, k + 1), c011 = at(i, j + 1, k + 1), c111 = at(i + 1, j + 1, k + 1);
    const c00 = c000 + (c100 - c000) * fx, c10 = c010 + (c110 - c010) * fx, c01 = c001 + (c101 - c001) * fx, c11 = c011 + (c111 - c011) * fx;
    const c0 = c00 + (c10 - c00) * fy, c1 = c01 + (c11 - c01) * fy;
    const v = c0 + (c1 - c0) * fz;
    if (grad) {
      const dx = ((c100 - c000) * (1 - fy) + (c110 - c010) * fy) * (1 - fz) + ((c101 - c001) * (1 - fy) + (c111 - c011) * fy) * fz;
      const dy = (c10 - c00) * (1 - fz) + (c11 - c01) * fz;
      const dz = c1 - c0;
      grad[0] = (A[0][0] * dx + A[1][0] * dy + A[2][0] * dz) / rms;
      grad[1] = (A[0][1] * dx + A[1][1] * dy + A[2][1] * dz) / rms;
      grad[2] = (A[0][2] * dx + A[1][2] * dy + A[2][2] * dz) / rms;
    }
    return (v - mean) / rms;
  }
  return { sample, mean, rms };
}

// ------------------------------------------------------------------ synchronous L-BFGS (small problems, interactive)
function lbfgsSync(f, x, maxIter, maxShift) {
  const n = x.length, m = 6;
  let g = new Float64Array(n), fx = f(x, g);
  const S = [], Y = [], RHO = [];
  const dot = (a, b) => { let s = 0; for (let i = 0; i < n; i++) s += a[i] * b[i]; return s; };
  let gamma = 0.002;
  for (let it = 0; it < maxIter; it++) {
    const q = Float64Array.from(g), al = [];
    for (let k = S.length - 1; k >= 0; k--) { al[k] = RHO[k] * dot(S[k], q); for (let i = 0; i < n; i++) q[i] -= al[k] * Y[k][i]; }
    for (let i = 0; i < n; i++) q[i] *= gamma;
    for (let k = 0; k < S.length; k++) { const b = RHO[k] * dot(Y[k], q); for (let i = 0; i < n; i++) q[i] += S[k][i] * (al[k] - b); }
    for (let i = 0; i < n; i++) q[i] = -q[i];
    let gd = dot(g, q);
    if (!(gd < 0)) { S.length = Y.length = RHO.length = 0; for (let i = 0; i < n; i++) q[i] = -g[i] * 0.002; gd = dot(g, q); }
    let mx = 0; for (let i = 0; i < n; i++) mx = Math.max(mx, Math.abs(q[i]));
    let step = mx > maxShift ? maxShift / mx : 1;
    const xn = new Float64Array(n), gn = new Float64Array(n);
    let ok = false, fn = 0;
    for (let ls = 0; ls < 10; ls++) {
      for (let i = 0; i < n; i++) xn[i] = x[i] + step * q[i];
      gn.fill(0); fn = f(xn, gn);
      if (fn <= fx + 1e-4 * step * gd) { ok = true; break; }
      step *= 0.4;
    }
    if (!ok) break;
    const s = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) { s[i] = xn[i] - x[i]; y[i] = gn[i] - g[i]; }
    const sy = dot(s, y);
    x.set(xn); const conv = Math.abs(fx - fn) < 1e-6 * Math.max(1, Math.abs(fn)); fx = fn; g = Float64Array.from(gn);
    if (sy > 1e-12) { S.push(s); Y.push(y); RHO.push(1 / sy); if (S.length > m) { S.shift(); Y.shift(); RHO.shift(); } gamma = sy / dot(y, y); }
    if (conv) break;
  }
  return fx;
}

// ------------------------------------------------------------------ real-space refinement session
/* store: RF store (xyz is edited in place); top: topology for it; sampler: mapSampler; moving: atom indices */
function rsrSession(store, top, sampler, moving, opts = {}) {
  const mov = Int32Array.from(moving);
  const isMov = new Uint8Array(store.n); for (const i of mov) isMov[i] = 1;
  const touch = (ids) => ids.some((i) => isMov[i]);
  const sub = {
    bonds: top.bonds.filter((b) => isMov[b.i] || isMov[b.j]),
    angles: top.angles.filter((a) => isMov[a.i] || isMov[a.j] || isMov[a.k]),
    tors: top.tors.filter((t) => isMov[t.i] || isMov[t.j] || isMov[t.k] || isMov[t.l]),
    chir: top.chir.filter((c) => isMov[c.c] || isMov[c.a1] || isMov[c.a2] || isMov[c.a3]),
    planes: top.planes.filter((p) => touch(p.ids)),
  };
  // non-bonded pairs: moving atoms against everything within reach (no symmetry mates in interactive mode)
  const xyz = store.xyz;
  const cs = 4.2, hash = new Map();
  const key = (x, y, z) => (Math.floor(x / cs) + 2048) * 16777216 + (Math.floor(y / cs) + 2048) * 4096 + (Math.floor(z / cs) + 2048);
  for (let i = 0; i < store.n; i++) { const k = key(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]); let l = hash.get(k); if (!l) { l = []; hash.set(k, l); } l.push(i); }
  const pairs = [];
  const seen = new Set();
  const els = store.atoms.map((a) => a.element), wat = store.atoms.map((a) => RF.WATERS.has(a.resName));
  for (const i of mov) {
    const gx = Math.floor(xyz[3 * i] / cs), gy = Math.floor(xyz[3 * i + 1] / cs), gz = Math.floor(xyz[3 * i + 2] / cs);
    for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) for (let c = -1; c <= 1; c++) {
      const l = hash.get((gx + a + 2048) * 16777216 + (gy + b + 2048) * 4096 + (gz + c + 2048)); if (!l) continue;
      for (const j of l) {
        if (j === i) continue;
        const lo = Math.min(i, j), hi = Math.max(i, j), kk = lo * 4194304 + hi;
        if (seen.has(kk)) continue; seen.add(kk);
        if (top.excl.has(top.exclKey(i, j))) continue;
        const ai = store.atoms[i].altLoc, aj = store.atoms[j].altLoc;
        if (ai !== ' ' && aj !== ' ' && ai !== aj) continue;
        pairs.push([lo, hi, -1, RF.minContact(els[lo], els[hi], wat[lo], wat[hi])]);
      }
    }
  }
  const nb = { pairs, images: [] };
  const zs = Float64Array.from(mov, (i) => (ZEL[els[i]] || 6) * store.occ[i]);
  const start = Float64Array.from(mov.length * 3 ? Array.from(mov).flatMap((i) => [xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]]) : []);
  const grad = new Float64Array(3 * store.n), gm = [0, 0, 0];
  let wMap = opts.wMap != null ? opts.wMap : 10;
  let pulls = [];
  function energy(v, g) {
    for (let k = 0; k < mov.length; k++) { const i = mov[k]; xyz[3 * i] = v[3 * k]; xyz[3 * i + 1] = v[3 * k + 1]; xyz[3 * i + 2] = v[3 * k + 2]; }
    if (g) grad.fill(0);
    let E = RF.geomTarget(sub, xyz, g ? grad : null) + RF.nonbondedTarget(nb, xyz, g ? grad : null);
    for (let k = 0; k < mov.length; k++) {
      const rho = sampler.sample(v[3 * k], v[3 * k + 1], v[3 * k + 2], g ? gm : null);
      E -= wMap * zs[k] * Math.min(rho, 4 + 0.25 * (rho - 4)); // soft cap: very strong density should not dominate
      if (g) { const f = rho > 4 ? 0.25 : 1; for (let q = 0; q < 3; q++) g[3 * k + q] -= wMap * zs[k] * f * gm[q]; }
    }
    for (const p of pulls) {
      const k = p.k; const dx = v[3 * k] - p.t[0], dy = v[3 * k + 1] - p.t[1], dz = v[3 * k + 2] - p.t[2];
      E += p.w * (dx * dx + dy * dy + dz * dz);
      if (g) { g[3 * k] += 2 * p.w * dx; g[3 * k + 1] += 2 * p.w * dy; g[3 * k + 2] += 2 * p.w * dz; }
    }
    if (g) for (let k = 0; k < mov.length; k++) { const i = mov[k]; g[3 * k] += grad[3 * i]; g[3 * k + 1] += grad[3 * i + 1]; g[3 * k + 2] += grad[3 * i + 2]; }
    return E;
  }
  const v = Float64Array.from(start);
  return {
    moving: mov,
    setWeight(w) { wMap = w; },
    // pull atom index (global) towards target with spring constant w
    setPull(i, target, w = 400) { const k = Array.prototype.indexOf.call(mov, i); pulls = k >= 0 && target ? [{ k, t: target, w }] : []; },
    step(n = 20) { energy(v, null); const E = lbfgsSync(energy, v, n, 0.25); energy(v, null); return E; },
    revert() { v.set(start); energy(v, null); },
    stats() {
      const st = {}; RF.geomTarget(sub, xyz, null, st);
      let rho = 0; for (let k = 0; k < mov.length; k++) rho += sampler.sample(v[3 * k], v[3 * k + 1], v[3 * k + 2], null);
      return { bond: st.bond.rms, angle: st.angle.rms, meanRho: mov.length ? rho / mov.length : 0 };
    },
  };
}

// ------------------------------------------------------------------ side chains
function nerf(A, B, C, bond, ang, tor) {
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const crs = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const nrm = (a) => { const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };
  const bc = nrm(sub(C, B)), n = nrm(crs(sub(B, A), bc)), m = crs(n, bc);
  const d = [-bond * Math.cos(ang * D2R), bond * Math.sin(ang * D2R) * Math.cos(tor * D2R), bond * Math.sin(ang * D2R) * Math.sin(tor * D2R)];
  return [C[0] + bc[0] * d[0] + m[0] * d[1] + n[0] * d[2], C[1] + bc[1] * d[0] + m[1] * d[1] + n[1] * d[2], C[2] + bc[2] * d[0] + m[2] * d[1] + n[2] * d[2]];
}
// z-matrix: [atom, a, b, c, torsion | 'cN' chi index (1-based), offset]
const SC = {
  SER: [['OG', 'CB', 'CA', 'N', 'c1']], CYS: [['SG', 'CB', 'CA', 'N', 'c1']],
  THR: [['OG1', 'CB', 'CA', 'N', 'c1'], ['CG2', 'CB', 'CA', 'N', 'c1', -120]],
  VAL: [['CG1', 'CB', 'CA', 'N', 'c1'], ['CG2', 'CB', 'CA', 'N', 'c1', 120]],
  LEU: [['CG', 'CB', 'CA', 'N', 'c1'], ['CD1', 'CG', 'CB', 'CA', 'c2'], ['CD2', 'CG', 'CB', 'CA', 'c2', 120]],
  ILE: [['CG1', 'CB', 'CA', 'N', 'c1'], ['CG2', 'CB', 'CA', 'N', 'c1', -120], ['CD1', 'CG1', 'CB', 'CA', 'c2']],
  MET: [['CG', 'CB', 'CA', 'N', 'c1'], ['SD', 'CG', 'CB', 'CA', 'c2'], ['CE', 'SD', 'CG', 'CB', 'c3']],
  MSE: [['CG', 'CB', 'CA', 'N', 'c1'], ['SE', 'CG', 'CB', 'CA', 'c2'], ['CE', 'SE', 'CG', 'CB', 'c3']],
  GLU: [['CG', 'CB', 'CA', 'N', 'c1'], ['CD', 'CG', 'CB', 'CA', 'c2'], ['OE1', 'CD', 'CG', 'CB', 'c3'], ['OE2', 'CD', 'CG', 'CB', 'c3', 180]],
  GLN: [['CG', 'CB', 'CA', 'N', 'c1'], ['CD', 'CG', 'CB', 'CA', 'c2'], ['OE1', 'CD', 'CG', 'CB', 'c3'], ['NE2', 'CD', 'CG', 'CB', 'c3', 180]],
  ASP: [['CG', 'CB', 'CA', 'N', 'c1'], ['OD1', 'CG', 'CB', 'CA', 'c2'], ['OD2', 'CG', 'CB', 'CA', 'c2', 180]],
  ASN: [['CG', 'CB', 'CA', 'N', 'c1'], ['OD1', 'CG', 'CB', 'CA', 'c2'], ['ND2', 'CG', 'CB', 'CA', 'c2', 180]],
  LYS: [['CG', 'CB', 'CA', 'N', 'c1'], ['CD', 'CG', 'CB', 'CA', 'c2'], ['CE', 'CD', 'CG', 'CB', 'c3'], ['NZ', 'CE', 'CD', 'CG', 'c4']],
  ARG: [['CG', 'CB', 'CA', 'N', 'c1'], ['CD', 'CG', 'CB', 'CA', 'c2'], ['NE', 'CD', 'CG', 'CB', 'c3'], ['CZ', 'NE', 'CD', 'CG', 'c4'], ['NH1', 'CZ', 'NE', 'CD', 0], ['NH2', 'CZ', 'NE', 'CD', 180]],
  PHE: [['CG', 'CB', 'CA', 'N', 'c1'], ['CD1', 'CG', 'CB', 'CA', 'c2'], ['CD2', 'CG', 'CB', 'CA', 'c2', 180], ['CE1', 'CD1', 'CG', 'CB', 180], ['CE2', 'CD2', 'CG', 'CB', 180], ['CZ', 'CE1', 'CD1', 'CG', 0]],
  TYR: [['CG', 'CB', 'CA', 'N', 'c1'], ['CD1', 'CG', 'CB', 'CA', 'c2'], ['CD2', 'CG', 'CB', 'CA', 'c2', 180], ['CE1', 'CD1', 'CG', 'CB', 180], ['CE2', 'CD2', 'CG', 'CB', 180], ['CZ', 'CE1', 'CD1', 'CG', 0], ['OH', 'CZ', 'CE1', 'CD1', 180]],
  HIS: [['CG', 'CB', 'CA', 'N', 'c1'], ['ND1', 'CG', 'CB', 'CA', 'c2'], ['CD2', 'CG', 'CB', 'CA', 'c2', 180], ['CE1', 'ND1', 'CG', 'CB', 180], ['NE2', 'CD2', 'CG', 'CB', 180]],
  TRP: [['CG', 'CB', 'CA', 'N', 'c1'], ['CD1', 'CG', 'CB', 'CA', 'c2'], ['CD2', 'CG', 'CB', 'CA', 'c2', 180], ['NE1', 'CD1', 'CG', 'CB', 180], ['CE2', 'CD2', 'CG', 'CB', 180],
    ['CE3', 'CD2', 'CG', 'CB', 0], ['CZ2', 'CE2', 'CD2', 'CG', 180], ['CZ3', 'CE3', 'CD2', 'CG', 180], ['CH2', 'CZ2', 'CE2', 'CD2', 0]],
  PRO: [['CG', 'CB', 'CA', 'N', 'c1'], ['CD', 'CG', 'CB', 'CA', 'c2']],
  ALA: [], GLY: [],
};
function dictBond(res, a, b) { const e = RF.LIB[res]; if (!e) return 1.52; const i = e.a.indexOf(a), j = e.a.indexOf(b); for (const x of e.b) if ((x[0] === i && x[1] === j) || (x[0] === j && x[1] === i)) return x[2]; return 1.52; }
function dictAngle(res, a, b, c) { const e = RF.LIB[res]; if (!e) return 110; const i = e.a.indexOf(a), j = e.a.indexOf(b), k = e.a.indexOf(c); for (const x of e.n) if (x[1] === j && ((x[0] === i && x[2] === k) || (x[0] === k && x[2] === i))) return x[3]; return 110; }
function rotamersOf(res) { const e = RF.LIB[res]; return e && e.r ? e.r.list : []; }
/* positions of CB and side-chain atoms for residue type `res` on backbone {N, CA, C}; chis in degrees */
function buildSideChain(res, bb, chis) {
  const P = { N: bb.N, CA: bb.CA, C: bb.C };
  if (res === 'GLY' || !SC[res]) return {};
  const cand = [122.6, -122.6].map((t) => nerf(bb.C, bb.N, bb.CA, dictBond(res, 'CA', 'CB'), dictAngle(res, 'N', 'CA', 'CB'), t));
  const vol = (cb) => {
    const a = [bb.N[0] - bb.CA[0], bb.N[1] - bb.CA[1], bb.N[2] - bb.CA[2]], b = [cb[0] - bb.CA[0], cb[1] - bb.CA[1], cb[2] - bb.CA[2]], c = [bb.C[0] - bb.CA[0], bb.C[1] - bb.CA[1], bb.C[2] - bb.CA[2]];
    return a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
  };
  P.CB = cand.find((cb) => vol(cb) < 0) || cand[0]; // L-amino acid
  const out = { CB: P.CB };
  for (const [nm, a, b, c, t, off] of SC[res]) {
    let tor = typeof t === 'string' ? (chis && chis[+t[1] - 1] != null ? chis[+t[1] - 1] : 180) : t;
    tor += off || 0;
    P[nm] = nerf(P[c], P[b], P[a], dictBond(res, nm, a), dictAngle(res, nm, a, b), tor);
    out[nm] = P[nm];
  }
  return out;
}
function dihedralPts(p0, p1, p2, p3) {
  const b0 = [p0[0] - p1[0], p0[1] - p1[1], p0[2] - p1[2]], b1 = [p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]], b2 = [p3[0] - p2[0], p3[1] - p2[1], p3[2] - p2[2]];
  const l = Math.hypot(...b1); const u = b1.map((v) => v / l);
  const dt = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const v = b0.map((q, k) => q - dt(b0, u) * u[k]), w = b2.map((q, k) => q - dt(b2, u) * u[k]);
  const cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
  return Math.atan2(dt(cr, w), dt(v, w)) / D2R;
}
/* current chi angles of a residue given name→position */
function chisOf(res, pos) {
  const e = RF.LIB[res]; if (!e || !e.r) return [];
  return e.r.chi.map((q) => { const p = q.map((k) => pos[e.a[k]]); return p.every(Boolean) ? dihedralPts(p[0], p[1], p[2], p[3]) : null; });
}
function nearestRotamer(res, pos) {
  const cur = chisOf(res, pos), list = rotamersOf(res);
  if (!list.length || cur.some((c) => c == null)) return null;
  let best = null;
  for (const [id, fr, ch] of list) {
    let s = 0; ch.forEach((c, k) => { let d = cur[k] - c; d -= 360 * Math.round(d / 360); if (res === 'PHE' || res === 'TYR' || res === 'ASP' || (res === 'GLU' && k === 2)) { if (k === ch.length - 1) d -= 180 * Math.round(d / 180); } s += d * d; });
    const rms = Math.sqrt(s / ch.length);
    if (!best || rms < best.rms) best = { id, freq: fr, rms };
  }
  return best;
}

// peptide flip: rotate C(i), O(i), N(i+1) by 180° about the CA(i)–CA(i+1) axis
function rotateAbout(p, a, b, ang) {
  const u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]]; const l = Math.hypot(...u); u[0] /= l; u[1] /= l; u[2] /= l;
  const v = [p[0] - a[0], p[1] - a[1], p[2] - a[2]];
  const c = Math.cos(ang), s = Math.sin(ang), d = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
  const cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
  return [a[0] + v[0] * c + cr[0] * s + u[0] * d * (1 - c), a[1] + v[1] * c + cr[1] * s + u[1] * d * (1 - c), a[2] + v[2] * c + cr[2] * s + u[2] * d * (1 - c)];
}

/* Build the next residue (alanine) after a residue with backbone prev = {N, CA, C, O?}: trans peptide, ideal
 * geometry (Engh & Huber), φ/ψ of the new residue chosen from favoured Ramachandran regions by the map.
 * score(points) → mean density in σ at the given atoms; clash(p) → penalty for a position (0 when free).
 * Returns {atoms: {N, CA, C, O, CB}, phi, psi, psiPrev, score, region}. */
const PHIPSI = [['α', -63, -42], ['α', -75, -25], ['α', -57, -55], ['β', -120, 130], ['β', -140, 155], ['β', -100, 115], ['PPII', -67, 145], ['PPII', -80, 160], ['bridge', -90, 0], ['αL', 60, 40]];
function buildNextResidue(prev, score, clash, opts = {}) {
  // ψ of the previous residue: the new N sits trans to the existing O. At a chain end that O is poorly defined,
  // so ψ(i) is searched too, around the O-derived value and the usual helix and strand values.
  let psiO = prev.O ? dihedralPts(prev.N, prev.CA, prev.C, prev.O) + 180 : null;
  if (psiO != null && psiO > 180) psiO -= 360;
  const psiPrevs = [];
  if (psiO != null) for (const d of [0, -20, 20]) psiPrevs.push(psiO + d);
  for (const v of [-45, -30, 120, 140, 160]) if (psiO == null || Math.abs(((v - psiO + 540) % 360) - 180) > 25) psiPrevs.push(v);
  const mid = (a, b) => [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2];
  let best = null;
  for (const psiPrev of psiPrevs) {
    const N = nerf(prev.N, prev.CA, prev.C, 1.329, 116.2, psiPrev);
    const CA = nerf(prev.CA, prev.C, N, 1.458, 121.7, 180);
    const sN = score([N, CA, mid(prev.C, N), mid(N, CA)]);
    const keepO = psiO != null && Math.abs(psiPrev - psiO) < 1e-6 ? 0.15 : 0; // trust the modelled O a little
    for (const [region, phi0, psi0] of PHIPSI) for (const dphi of [-15, 0, 15]) for (const dpsi of [-20, 0, 20]) {
      const phi = phi0 + dphi, psi = psi0 + dpsi;
      const C = nerf(prev.C, N, CA, 1.525, 111.2, phi);
      const O = nerf(N, CA, C, 1.231, 120.8, psi + 180);
      const sc = buildSideChain('ALA', { N, CA, C });
      const atoms = { N, CA, C, O, CB: sc.CB };
      // look one residue ahead: ψ also places N and CA of residue i+2, which must sit in density too
      const N2 = nerf(N, CA, C, 1.329, 116.2, psi), CA2 = nerf(CA, C, N2, 1.458, 121.7, 180);
      const prior = region === 'α' || region === 'β' || region === 'PPII' ? 0 : region === 'bridge' ? -0.3 : -0.5;
      let pen = 0; if (clash) for (const k of ['N', 'CA', 'C', 'O', 'CB']) pen += clash(atoms[k]);
      const dens = (2 * sN + 3 * score([C, O, atoms.CB, mid(CA, C), mid(C, N2)]) + 2 * score([N2, CA2, mid(N2, CA2)])) / 7;
      const cont = opts.prevRegion && opts.prevRegion === region ? 0.25 : 0;
      // closing a gap: the next residue already exists, so N and CA of i+2 should land on its N and CA
      const close = opts.next ? 1.5 * (Math.hypot(N2[0] - opts.next.N[0], N2[1] - opts.next.N[1], N2[2] - opts.next.N[2]) + (opts.next.CA ? Math.hypot(CA2[0] - opts.next.CA[0], CA2[1] - opts.next.CA[1], CA2[2] - opts.next.CA[2]) : 0)) : 0;
      const s = dens + prior + cont + keepO - pen - close - 0.002 * (dphi * dphi + dpsi * dpsi) / 100;
      if (!best || s > best.score) best = { atoms, phi, psi, psiPrev, score: s, region, gapToNext: opts.next ? Math.hypot(N2[0] - opts.next.N[0], N2[1] - opts.next.N[1], N2[2] - opts.next.N[2]) : null };
    }
  }
  // the previous O, idealised in the new peptide plane (opposite the new N about CA–C)
  if (prev.O || best.psiPrev !== psiO) best.atoms.Oprev = nerf(prev.N, prev.CA, prev.C, 1.231, 120.8, best.psiPrev + 180);
  return best;
}
RF.buildNextResidue = buildNextResidue;

RF.mapSampler = mapSampler;
RF.lbfgsSync = lbfgsSync;
RF.rsrSession = rsrSession;
RF.buildSideChain = buildSideChain;
RF.rotamersOf = rotamersOf;
RF.chisOf = chisOf;
RF.nearestRotamer = nearestRotamer;
RF.rotateAbout = rotateAbout;
RF.dihedralPts = dihedralPts;
RF.SIDECHAIN_TYPES = Object.keys(SC);
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — ligand fitting: conformers from the restraint dictionary, search of the map for unmodelled
 * density, rigid-body and then flexible real-space fitting, and a ranked score for every candidate pose.
 * Nothing here edits the model: the caller decides what to merge. */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});
const MR = root.MR;
const ZEL = { C: 6, N: 7, O: 8, S: 16, SE: 34, P: 15, F: 9, CL: 17, BR: 35, I: 53, B: 5, FE: 26, MG: 12, ZN: 30 };
const POLAR = new Set(['N', 'O']);
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const crs = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const d2 = (a, b) => (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2;
const mv = (M, v) => [M[0] * v[0] + M[1] * v[1] + M[2] * v[2], M[3] * v[0] + M[4] * v[1] + M[5] * v[2], M[6] * v[0] + M[7] * v[1] + M[8] * v[2]];
const mm = (A, B) => { const C = new Array(9); for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) C[3 * r + c] = A[3 * r] * B[c] + A[3 * r + 1] * B[3 + c] + A[3 * r + 2] * B[6 + c]; return C; };
function axisAngle(w) {
  const t = Math.hypot(w[0], w[1], w[2]); if (t < 1e-12) return [1, 0, 0, 0, 1, 0, 0, 0, 1];
  const [x, y, z] = [w[0] / t, w[1] / t, w[2] / t], c = Math.cos(t), s = Math.sin(t), C = 1 - c;
  return [c + x * x * C, x * y * C - z * s, x * z * C + y * s, y * x * C + z * s, c + y * y * C, y * z * C - x * s, z * x * C - y * s, z * y * C + x * s, c + z * z * C];
}
function quatMat(q) {
  const [w, x, y, z] = q;
  return [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y), 2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x), 2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)];
}
function randomQuat(rng) { // Shoemake
  const u1 = rng(), u2 = rng() * 2 * Math.PI, u3 = rng() * 2 * Math.PI;
  const a = Math.sqrt(1 - u1), b = Math.sqrt(u1);
  return [a * Math.sin(u2), a * Math.cos(u2), b * Math.sin(u3), b * Math.cos(u3)];
}

// ------------------------------------------------------------------ ligand templates
/* Coordinates stored in a restraint or Chemical Component CIF (x/y/z, model_Cartn_* or the ideal set). */
function cifLigandCoords(text) {
  const out = {};
  for (const b of RF.parseCifBlocks(text)) {
    const atoms = RF.cifCategory(b, '_chem_comp_atom');
    if (!atoms.length) continue;
    const code = (atoms[0].comp_id || b.name.replace(/^comp_/, '')).toUpperCase();
    const m = new Map();
    for (const a of atoms) {
      const num = (v) => { const f = parseFloat(v); return isFinite(f) ? f : NaN; };
      let p = [num(a.x), num(a.y), num(a.z)];
      if (!p.every(isFinite)) p = [num(a.model_cartn_x), num(a.model_cartn_y), num(a.model_cartn_z)];
      if (!p.every(isFinite)) p = [num(a.pdbx_model_cartn_x_ideal), num(a.pdbx_model_cartn_y_ideal), num(a.pdbx_model_cartn_z_ideal)];
      if (p.every(isFinite)) m.set((a.atom_id || '').replace(/"/g, ''), p);
    }
    if (m.size) out[code] = m;
  }
  return out;
}
/* entry: compact library entry {a, e, b, n, t, c, p}; coords: optional Map name → xyz */
function ligandTemplate(code, entry, coords) {
  const names = entry.a.slice(), els = entry.e.map((e) => (e || 'C').toUpperCase());
  let xyz = null;
  if (coords && names.every((nm) => coords.has(nm))) {
    xyz = new Float64Array(3 * names.length);
    names.forEach((nm, i) => xyz.set(coords.get(nm), 3 * i));
    // all zeros (common placeholder) is not a conformer
    let s = 0; for (const v of xyz) s += Math.abs(v); if (s < 1e-3) xyz = null;
  }
  return { code, names, els, entry, xyz };
}
function atomRecords(tmpl, xyz, chain, resSeq, B) {
  return tmpl.names.map((nm, i) => ({ het: true, name: nm, rawName: null, altLoc: ' ', resName: tmpl.code, chain: chain || 'Z', resSeq: resSeq || 1, iCode: ' ',
    x: xyz[3 * i], y: xyz[3 * i + 1], z: xyz[3 * i + 2], occ: 1, b: B || 30, element: tmpl.els[i], charge: '', aniso: null, segId: '' }));
}
function ligandTopology(tmpl) {
  if (tmpl._top) return tmpl._top;
  const z = new Float64Array(3 * tmpl.names.length);
  for (let i = 0; i < tmpl.names.length; i++) z[3 * i] = i * 1.5;
  const store = RF.buildStore({ atoms: atomRecords(tmpl, z) }, { log: () => {} });
  const top = RF.buildTopology(store, { log: () => {}, userLib: { [tmpl.code]: tmpl.entry } });
  tmpl._top = { store, top };
  return tmpl._top;
}

// ------------------------------------------------------------------ conformers from the restraints
function conformerEnergy(top, n, x, g, wRep) {
  let E = RF.geomTarget(top, x, g);
  if (wRep > 0) {
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
      if (top.excl.has(top.exclKey(i, j))) continue;
      const dx = x[3 * i] - x[3 * j], dy = x[3 * i + 1] - x[3 * j + 1], dz = x[3 * i + 2] - x[3 * j + 2];
      const r2 = dx * dx + dy * dy + dz * dz;
      if (r2 >= 9) continue;
      const r = Math.sqrt(r2) || 1e-6, dv = 3.0 - r;
      E += wRep * dv * dv;
      if (g) { const f = -2 * wRep * dv / r; g[3 * i] += f * dx; g[3 * i + 1] += f * dy; g[3 * i + 2] += f * dz; g[3 * j] -= f * dx; g[3 * j + 1] -= f * dy; g[3 * j + 2] -= f * dz; }
    }
  }
  return E;
}
function treeStart(top, n, rng) {
  // classical MDS of bond-graph distances (with random shortening for folded variants): untangled rings and chains
  const nb = Array.from({ length: n }, () => []);
  for (const b of top.bonds) { nb[b.i].push(b.j); nb[b.j].push(b.i); }
  const D = new Float64Array(n * n);
  const fold = 0.55 + 0.45 * rng();
  for (let s = 0; s < n; s++) {
    const dist = new Int32Array(n).fill(-1); dist[s] = 0; const q = [s];
    while (q.length) { const i = q.shift(); for (const j of nb[i]) if (dist[j] < 0) { dist[j] = dist[i] + 1; q.push(j); } }
    for (let t = 0; t < n; t++) {
      const k = dist[t] < 0 ? 6 : dist[t];
      let v = k === 0 ? 0 : k === 1 ? 1.5 : k === 2 ? 2.45 : 1.25 * k + 0.4;
      if (k > 3) v *= fold + (1 - fold) * rng();
      D[s * n + t] = v;
    }
  }
  for (let s = 0; s < n; s++) for (let t = s + 1; t < n; t++) { const v = 0.5 * (D[s * n + t] + D[t * n + s]); D[s * n + t] = D[t * n + s] = v; }
  // B = -1/2 J D² J
  const B = new Float64Array(n * n), rm = new Float64Array(n); let tm = 0;
  for (let s = 0; s < n; s++) for (let t = 0; t < n; t++) { const v = D[s * n + t] ** 2; rm[s] += v / n; tm += v / (n * n); }
  for (let s = 0; s < n; s++) for (let t = 0; t < n; t++) B[s * n + t] = -0.5 * (D[s * n + t] ** 2 - rm[s] - rm[t] + tm);
  const x = new Float64Array(3 * n);
  for (let ax = 0; ax < 3; ax++) {
    let v = Float64Array.from({ length: n }, () => rng() - 0.5), lam = 0;
    for (let it = 0; it < 150; it++) {
      const w = new Float64Array(n);
      for (let s = 0; s < n; s++) { let acc = 0; for (let t = 0; t < n; t++) acc += B[s * n + t] * v[t]; w[s] = acc; }
      const l = Math.hypot(...w) || 1; lam = l; for (let s = 0; s < n; s++) v[s] = w[s] / l;
    }
    const sc = Math.sqrt(Math.max(lam, 1e-3));
    for (let s = 0; s < n; s++) x[3 * s + ax] = v[s] * sc + 0.3 * MR.gauss(rng);
    for (let s = 0; s < n; s++) for (let t = 0; t < n; t++) B[s * n + t] -= lam * v[s] * v[t];
  }
  return x;
}
// distance targets: bonds, 1-3 distances from the angles (law of cosines), lower bounds for distant pairs
function dgPairs(top, n) {
  const P = [];
  const bl = new Map();
  for (const b of top.bonds) { P.push([b.i, b.j, b.d, 100, 0]); bl.set(Math.min(b.i, b.j) + ',' + Math.max(b.i, b.j), b.d); }
  const L = (i, j) => bl.get(Math.min(i, j) + ',' + Math.max(i, j)) || 1.5;
  for (const a of top.angles) { const d1 = L(a.i, a.j), d2_ = L(a.j, a.k); P.push([a.i, a.k, Math.sqrt(d1 * d1 + d2_ * d2_ - 2 * d1 * d2_ * Math.cos(a.v)), 30, 0]); }
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (!top.excl.has(top.exclKey(i, j))) P.push([i, j, 3.0, 3, 1]);
  return P;
}
function dgEnergy(P, n, x, g, k4) {
  let E = 0;
  for (const [i, j, t, w, lower] of P) {
    let dd = 0; const dv = [0, 0, 0, 0];
    for (let q = 0; q < 4; q++) { dv[q] = x[4 * i + q] - x[4 * j + q]; dd += dv[q] * dv[q]; }
    const d = Math.sqrt(dd) || 1e-6;
    if (lower && d >= t) continue;
    const e = d - t; E += w * e * e;
    if (g) { const f = 2 * w * e / d; for (let q = 0; q < 4; q++) { g[4 * i + q] += f * dv[q]; g[4 * j + q] -= f * dv[q]; } }
  }
  if (k4) for (let i = 0; i < n; i++) { const v = x[4 * i + 3]; E += k4 * v * v; if (g) g[4 * i + 3] += 2 * k4 * v; }
  return E;
}
function drms(a, b, n) {
  let s = 0, c = 0;
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
    const da = Math.sqrt(d2([a[3 * i], a[3 * i + 1], a[3 * i + 2]], [a[3 * j], a[3 * j + 1], a[3 * j + 2]]));
    const db = Math.sqrt(d2([b[3 * i], b[3 * i + 1], b[3 * i + 2]], [b[3 * j], b[3 * j + 1], b[3 * j + 2]]));
    s += (da - db) ** 2; c++;
  }
  return c ? Math.sqrt(s / c) : 0;
}
// distance-RMS over a subset of atoms (internal geometry of one fragment in two conformers)
function drmsOf(a, b, idx) {
  let s = 0, c = 0;
  for (let u = 0; u < idx.length; u++) for (let v = u + 1; v < idx.length; v++) {
    const i = idx[u], j = idx[v];
    const da = Math.hypot(a[3 * i] - a[3 * j], a[3 * i + 1] - a[3 * j + 1], a[3 * i + 2] - a[3 * j + 2]);
    const db = Math.hypot(b[3 * i] - b[3 * j], b[3 * i + 1] - b[3 * j + 1], b[3 * i + 2] - b[3 * j + 2]);
    s += (da - db) ** 2; c++;
  }
  return c ? Math.sqrt(s / c) : 0;
}
function centre(x, n) {
  const c = [0, 0, 0];
  for (let i = 0; i < n; i++) { c[0] += x[3 * i]; c[1] += x[3 * i + 1]; c[2] += x[3 * i + 2]; }
  c[0] /= n; c[1] /= n; c[2] /= n;
  const y = new Float64Array(3 * n);
  for (let i = 0; i < n; i++) { y[3 * i] = x[3 * i] - c[0]; y[3 * i + 1] = x[3 * i + 1] - c[1]; y[3 * i + 2] = x[3 * i + 2] - c[2]; }
  return y;
}
/* Conformers that satisfy the dictionary (bonds, angles, planes, chirality); diverse by internal distances. */
function generateConformers(tmpl, opts = {}) {
  const { top } = ligandTopology(tmpl);
  const n = tmpl.names.length, nMax = opts.max || 8, attempts = opts.attempts || Math.max(12, 3 * nMax);
  const rng = MR.mulberry32(opts.seed || 1234);
  const out = [];
  const good = (x) => { const st = {}; RF.geomTarget(top, x, null, st); return { ok: st.bond.rms < 0.04 && st.angle.rms < 5 && st.chir.rms < 0.4 && st.plane.rms < 0.06, st }; };
  const tryAdd = (x, src) => {
    const q = good(x); if (opts.debug) opts.debug(q.st); if (!q.ok) return false;
    const c = centre(x, n);
    for (const o of out) if (drms(o.xyz, c, n) < (opts.minDiff || 0.35)) return false;
    out.push({ xyz: c, src, bond: q.st.bond.rms });
    return true;
  };
  const relax = (x, it1, it2) => {
    if (n === 1) return x;
    RF.lbfgsSync((v, g) => conformerEnergy(top, n, v, g, 0), x, it1, 0.5);
    RF.lbfgsSync((v, g) => conformerEnergy(top, n, v, g, 2), x, it2, 0.3);
    return x;
  };
  // distance-geometry pre-embedding in 4D (tangled rings unfold through the 4th dimension), then squeezed to 3D
  const dg = dgPairs(top, n);
  const embed = (x3) => {
    if (n < 4) return x3;
    const x4 = new Float64Array(4 * n);
    for (let i = 0; i < n; i++) { x4[4 * i] = x3[3 * i]; x4[4 * i + 1] = x3[3 * i + 1]; x4[4 * i + 2] = x3[3 * i + 2]; x4[4 * i + 3] = 1.5 * MR.gauss(rng); }
    for (const k4 of [0, 0.05, 0.5, 5]) RF.lbfgsSync((v, g) => dgEnergy(dg, n, v, g, k4), x4, 150, 0.5);
    for (let i = 0; i < n; i++) { x3[3 * i] = x4[4 * i]; x3[3 * i + 1] = x4[4 * i + 1]; x3[3 * i + 2] = x4[4 * i + 2]; }
    return x3;
  };
  if (tmpl.xyz) { const x = Float64Array.from(tmpl.xyz); relax(x, 30, 60); tryAdd(x, 'dictionary coordinates'); }
  for (let a = 0; a < attempts && out.length < nMax; a++) {
    const x = n === 1 ? new Float64Array(3) : embed(treeStart(top, n, rng));
    relax(x, opts.it1 || 250, opts.it2 || 200);
    tryAdd(x, 'generated');
  }
  if (!out.length) throw new Error(`Could not build ${tmpl.code} from its restraints (the dictionary may be incomplete).`);
  return out;
}

// ------------------------------------------------------------------ map grid
function gridOf(map) {
  const cell = MR.makeCell(map.cell), N = map.N, d = map.data;
  let s = 0, s2 = 0; for (let i = 0; i < d.length; i++) { s += d[i]; s2 += d[i] * d[i]; }
  const mean = s / d.length, rms = Math.sqrt(Math.max(1e-30, s2 / d.length - mean * mean));
  const at = (i, j, k) => (d[(((i % N[0]) + N[0]) % N[0]) + N[0] * ((((j % N[1]) + N[1]) % N[1]) + N[1] * (((k % N[2]) + N[2]) % N[2]))] - mean) / rms;
  const sampler = RF.mapSampler({ data: d, N, cell: map.cell, mean, rms });
  const spacing = [0, 1, 2].map((r) => Math.hypot(cell.O[r], cell.O[3 + r], cell.O[6 + r]) / N[r]);
  return { cell, N, at, sampler, mean, rms, spacing, voxel: cell.volume / (N[0] * N[1] * N[2]) };
}

// Gaussian blur of a periodic grid (separable along the grid axes): a smoother map for the coarse search
function blurGrid(map, sigmaA) {
  const cell = MR.makeCell(map.cell), N = map.N;
  let cur = Float32Array.from(map.data), tmp = new Float32Array(cur.length);
  for (let ax = 0; ax < 3; ax++) {
    const sp = Math.hypot(cell.O[ax], cell.O[3 + ax], cell.O[6 + ax]) / N[ax];
    const sv = sigmaA / sp, r = Math.max(1, Math.ceil(3 * sv));
    const k = new Float32Array(2 * r + 1); let ks = 0;
    for (let t = -r; t <= r; t++) { k[t + r] = Math.exp(-0.5 * (t / sv) ** 2); ks += k[t + r]; }
    for (let t = 0; t < k.length; t++) k[t] /= ks;
    const [n0, n1, n2] = N, st = ax === 0 ? 1 : ax === 1 ? n0 : n0 * n1, len = N[ax];
    for (let z = 0; z < n2; z++) for (let y = 0; y < n1; y++) for (let x = 0; x < n0; x++) {
      const idx = x + n0 * (y + n1 * z), pos = ax === 0 ? x : ax === 1 ? y : z, b0 = idx - pos * st;
      let v = 0;
      for (let t = -r; t <= r; t++) { let q = pos + t; if (q < 0) q += len; else if (q >= len) q -= len; v += k[t + r] * cur[b0 + q * st]; }
      tmp[idx] = v;
    }
    const sw = cur; cur = tmp; tmp = sw;
  }
  return { data: cur, N, cell: map.cell };
}

// symmetry/lattice images of a set of points that fall inside a fractional box
function imagesInBox(points, cell, ops, flo, fhi) {
  const out = [];
  points.forEach((p, idx) => {
    const f = mv(cell.M, p);
    for (const op of ops) {
      const g = [0, 1, 2].map((r) => op.R[3 * r] * f[0] + op.R[3 * r + 1] * f[1] + op.R[3 * r + 2] * f[2] + op.t[r]);
      const lo = [0, 1, 2].map((r) => Math.ceil(flo[r] - g[r])), hi = [0, 1, 2].map((r) => Math.floor(fhi[r] - g[r]));
      for (let a = lo[0]; a <= hi[0]; a++) for (let b = lo[1]; b <= hi[1]; b++) for (let c = lo[2]; c <= hi[2]; c++) {
        const q = mv(cell.O, [g[0] + a, g[1] + b, g[2] + c]);
        const ident = op.R.every((v, k) => Math.abs(v - [1, 0, 0, 0, 1, 0, 0, 0, 1][k]) < 1e-6) && op.t.every((v) => Math.abs(v) < 1e-6) && !a && !b && !c;
        out.push({ p: q, i: idx, ident });
      }
    }
  });
  return out;
}
function spatialHash(items, cs) {
  const h = new Map();
  const key = (x, y, z) => (Math.floor(x / cs) + 4096) * 67108864 + (Math.floor(y / cs) + 4096) * 8192 + (Math.floor(z / cs) + 4096);
  for (let k = 0; k < items.length; k++) { const p = items[k].p, kk = key(p[0], p[1], p[2]); let l = h.get(kk); if (!l) { l = []; h.set(kk, l); } l.push(k); }
  return {
    query(p, r, fn) {
      const n = Math.ceil(r / cs), gx = Math.floor(p[0] / cs), gy = Math.floor(p[1] / cs), gz = Math.floor(p[2] / cs), r2 = r * r;
      for (let a = -n; a <= n; a++) for (let b = -n; b <= n; b++) for (let c = -n; c <= n; c++) {
        const l = h.get((gx + a + 4096) * 67108864 + (gy + b + 4096) * 8192 + (gz + c + 4096)); if (!l) continue;
        for (const k of l) { const q = items[k].p, dd = d2(p, q); if (dd <= r2) fn(k, dd); }
      }
    },
  };
}

// ------------------------------------------------------------------ sites: unmodelled density next to the model
/* ctx: {store, g2, gd, ops, dmin}. Density above `level` σ in 2mFo−DFc that is not explained by the protein
 * (waters are ignored, since a ligand may have been covered by waters), connected into blobs. */
function findSites(ctx, opts = {}) {
  const { store, g2, gd, ops } = ctx, cell = g2.cell, N = g2.N;
  const level = opts.level || 1.0, pad = opts.pad || 10;
  const prot = [], wat = [];
  for (let i = 0; i < store.n; i++) (RF.WATERS.has(store.atoms[i].resName) ? wat : prot).push(i);
  const pos = (i) => [store.xyz[3 * i], store.xyz[3 * i + 1], store.xyz[3 * i + 2]];
  let lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
  for (const i of prot) { const p = pos(i); for (let r = 0; r < 3; r++) { lo[r] = Math.min(lo[r], p[r]); hi[r] = Math.max(hi[r], p[r]); } }
  lo = lo.map((v) => v - pad); hi = hi.map((v) => v + pad);
  const corners = []; for (const x of [lo[0], hi[0]]) for (const y of [lo[1], hi[1]]) for (const z of [lo[2], hi[2]]) corners.push(mv(cell.M, [x, y, z]));
  const flo = [0, 1, 2].map((r) => Math.min(...corners.map((c) => c[r]))), fhi = [0, 1, 2].map((r) => Math.max(...corners.map((c) => c[r])));
  const minSp = Math.min(...g2.spacing), s = Math.max(1, Math.round((opts.step || 0.55) / minSp));
  const i0 = [0, 1, 2].map((r) => Math.floor(flo[r] * N[r])), dims = [0, 1, 2].map((r) => Math.floor((Math.ceil(fhi[r] * N[r]) - i0[r]) / s) + 1);
  const NT = dims[0] * dims[1] * dims[2];
  if (NT > 40e6) throw new Error('The model is too large for the ligand search grid.');
  const cart = (bx, by, bz) => mv(cell.O, [(i0[0] + bx * s) / N[0], (i0[1] + by * s) / N[1], (i0[2] + bz * s) / N[2]]);
  const val = (bx, by, bz) => g2.at(i0[0] + bx * s, i0[1] + by * s, i0[2] + bz * s);
  // protein mask (with symmetry mates)
  const padF = [0, 1, 2].map((r) => 3 * Math.hypot(cell.M[3 * r], cell.M[3 * r + 1], cell.M[3 * r + 2]));
  const pimg = imagesInBox(prot.map(pos), cell, ops, flo.map((v, r) => v - padF[r]), fhi.map((v, r) => v + padF[r])).map((im) => ({ p: im.p, i: prot[im.i], ident: im.ident }));
  const wimg = imagesInBox(wat.map(pos), cell, ops, flo, fhi).map((im) => ({ p: im.p, i: wat[im.i], ident: im.ident }));
  const rMask = Math.max(1.5, Math.min(2.1, 1.2 + 0.25 * (ctx.dmin || 2)));
  const mask = new Uint8Array(NT);
  const rIdx = [0, 1, 2].map((r) => Math.ceil(rMask * Math.hypot(cell.M[3 * r], cell.M[3 * r + 1], cell.M[3 * r + 2]) * N[r] / s));
  for (const im of pimg) {
    const f = mv(cell.M, im.p), u = [0, 1, 2].map((r) => (f[r] * N[r] - i0[r]) / s);
    const c0 = u.map(Math.round);
    for (let c = c0[2] - rIdx[2]; c <= c0[2] + rIdx[2]; c++) { if (c < 0 || c >= dims[2]) continue;
      for (let b = c0[1] - rIdx[1]; b <= c0[1] + rIdx[1]; b++) { if (b < 0 || b >= dims[1]) continue;
        for (let a = c0[0] - rIdx[0]; a <= c0[0] + rIdx[0]; a++) { if (a < 0 || a >= dims[0]) continue;
          const k = a + dims[0] * (b + dims[1] * c); if (mask[k]) continue;
          if (d2(cart(a, b, c), im.p) <= rMask * rMask) mask[k] = 1;
        } } }
  }
  // connected blobs above the level
  const lab = new Int32Array(NT); const comps = [];
  const voxel = g2.voxel * s * s * s;
  for (let k0 = 0; k0 < NT; k0++) {
    if (lab[k0] || mask[k0]) continue;
    const a0 = k0 % dims[0], b0 = Math.floor(k0 / dims[0]) % dims[1], c0 = Math.floor(k0 / (dims[0] * dims[1]));
    if (val(a0, b0, c0) < level) continue;
    const id = comps.length + 1, stack = [k0], pts = []; lab[k0] = id;
    let sum = 0, mx = -Infinity, cx = 0, cy = 0, cz = 0, wsum = 0, big = false;
    while (stack.length) {
      const k = stack.pop(), a = k % dims[0], b = Math.floor(k / dims[0]) % dims[1], c = Math.floor(k / (dims[0] * dims[1]));
      const v = val(a, b, c), p = cart(a, b, c);
      pts.push(k); sum += v; mx = Math.max(mx, v); const w = v - level + 0.2; cx += w * p[0]; cy += w * p[1]; cz += w * p[2]; wsum += w;
      if (pts.length > 60000) { big = true; }
      for (const [da, db, dc] of [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]]) {
        const aa = a + da, bb = b + db, cc = c + dc;
        if (aa < 0 || bb < 0 || cc < 0 || aa >= dims[0] || bb >= dims[1] || cc >= dims[2]) continue;
        const kk = aa + dims[0] * (bb + dims[1] * cc);
        if (lab[kk] || mask[kk]) continue;
        if (val(aa, bb, cc) < level) continue;
        lab[kk] = id; stack.push(kk);
      }
    }
    comps.push({ id, pts, vol: pts.length * voxel, sum, peak: mx, centroid: [cx / wsum, cy / wsum, cz / wsum], big });
  }
  const vMin = opts.vMin || 12, vMax = opts.vMax || 5000;
  let sites = comps.filter((c) => c.vol >= vMin && c.vol <= vMax && !c.big);
  if (opts.debugSites) opts.debugSites({ comps: comps.map((c) => ({ vol: c.vol, big: c.big, centroid: c.centroid, peak: c.peak })), NT, dims, level });
  const phash = spatialHash(pimg, 4);
  for (const c of sites) {
    const P = c.pts.map((k) => { const a = k % dims[0], b = Math.floor(k / dims[0]) % dims[1], cc = Math.floor(k / (dims[0] * dims[1])); return cart(a, b, cc); });
    c.points = P;
    let sd = 0, md = -Infinity, nd = 0;
    for (const p of P) { const v = ctx.gd.sampler.sample(p[0], p[1], p[2], null); sd += v; md = Math.max(md, v); if (v >= 3) nd++; }
    c.meanDiff = sd / P.length; c.maxDiff = md; c.fracDiff3 = nd / P.length;
    // contacts with the deposited copy and with any copy
    const near = new Set(), nearAll = new Set();
    for (let q = 0; q < P.length; q += Math.max(1, Math.floor(P.length / 400))) phash.query(P[q], 4.0, (k) => { nearAll.add(k); if (pimg[k].ident) near.add(pimg[k].i); });
    c.contacts = near.size; c.contactsAll = nearAll.size;
    let rg = 0; for (const p of P) rg += d2(p, c.centroid); c.rg = Math.sqrt(rg / P.length);
    c.evidence = c.vol * Math.min(3, c.sum / c.pts.length);
    // waters inside the blob (any symmetry copy)
    c.waters = [];
    for (const im of wimg) {
      const f = mv(cell.M, im.p), u = [0, 1, 2].map((r) => Math.round((f[r] * N[r] - i0[r]) / s));
      let hit = false;
      for (let a = -1; a <= 1 && !hit; a++) for (let b = -1; b <= 1 && !hit; b++) for (let cc = -1; cc <= 1 && !hit; cc++) {
        const x = u[0] + a, y = u[1] + b, z = u[2] + cc;
        if (x < 0 || y < 0 || z < 0 || x >= dims[0] || y >= dims[1] || z >= dims[2]) continue;
        if (lab[x + dims[0] * (y + dims[1] * z)] === c.id) hit = true;
      }
      if (hit) c.waters.push({ i: im.i, p: im.p });
    }
  }
  sites = sites.filter((c) => c.contactsAll > 0);
  sites.sort((a, b) => b.evidence - a.evidence);
  // symmetry duplicates: keep the copy touching the deposited model most
  const keep = [];
  for (const c of sites) {
    let dup = -1;
    for (let q = 0; q < keep.length; q++) {
      const o = keep[q];
      if (Math.abs(o.vol - c.vol) > 0.6 * Math.max(o.vol, c.vol)) continue;
      const im = imagesInBox([c.centroid], cell, ops, mv(cell.M, o.centroid).map((v) => v - 0.2), mv(cell.M, o.centroid).map((v) => v + 0.2));
      if (im.some((x) => !x.ident && d2(x.p, o.centroid) < 4)) { dup = q; break; }
    }
    if (dup < 0) keep.push(c);
    else if (c.contacts > keep[dup].contacts) keep[dup] = c;
  }
  keep.sort((a, b) => b.evidence - a.evidence);
  const maxSites = opts.maxSites || 10;
  const res = keep.slice(0, maxSites).map((c, k) => ({ id: k + 1, centroid: c.centroid, vol: c.vol, peak: c.peak, meanRho: c.sum / c.pts.length, meanDiff: c.meanDiff, maxDiff: c.maxDiff, fracDiff3: c.fracDiff3,
    contacts: c.contacts, rg: c.rg, evidence: c.evidence, points: c.points, waters: c.waters, source: '2mFo-DFc' }));
  // weak ligands (partial occupancy, or sitting where the model has waters) can stay below the 2mFo−DFc level while
  // mFo−DFc shows them clearly: positive difference blobs next to the protein become sites too, built from the
  // 2mFo−DFc density around them at a lower level. The pose score still decides; these only add places to look.
  const nDiff = opts.maxDiffSites != null ? opts.maxDiffSites : 3, dLevel = opts.diffLevel || 3.0;
  if (nDiff > 0 && ctx.gd) {
    const dl = new Int32Array(NT), dcomps = [];
    const dval = (a, b, c) => { const p = cart(a, b, c); return ctx.gd.sampler.sample(p[0], p[1], p[2], null); };
    for (let k0 = 0; k0 < NT; k0++) {
      if (dl[k0] || mask[k0]) continue;
      const a0 = k0 % dims[0], b0 = Math.floor(k0 / dims[0]) % dims[1], c0 = Math.floor(k0 / (dims[0] * dims[1]));
      if (dval(a0, b0, c0) < dLevel) continue;
      const id = dcomps.length + 1, stack = [k0]; dl[k0] = id; let w = 0, cx = 0, cy = 0, cz = 0, np = 0, mx = 0;
      while (stack.length) {
        const k = stack.pop(), a = k % dims[0], b = Math.floor(k / dims[0]) % dims[1], c = Math.floor(k / (dims[0] * dims[1]));
        const v = dval(a, b, c), p = cart(a, b, c); np++; w += v - dLevel + 0.5; cx += (v - dLevel + 0.5) * p[0]; cy += (v - dLevel + 0.5) * p[1]; cz += (v - dLevel + 0.5) * p[2]; mx = Math.max(mx, v);
        for (const [da, db, dc] of [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]]) {
          const aa = a + da, bb = b + db, cc = c + dc;
          if (aa < 0 || bb < 0 || cc < 0 || aa >= dims[0] || bb >= dims[1] || cc >= dims[2]) continue;
          const kk = aa + dims[0] * (bb + dims[1] * cc); if (dl[kk] || mask[kk]) continue;
          if (dval(aa, bb, cc) < dLevel) continue; dl[kk] = id; stack.push(kk);
        }
      }
      dcomps.push({ centroid: [cx / w, cy / w, cz / w], vol: np * voxel, weight: w * voxel, peak: mx });
    }
    dcomps.sort((a, b) => b.weight - a.weight);
    const added = [];
    for (const dc of dcomps) {
      if (added.length >= nDiff || dc.vol < (opts.diffVMin || 4)) continue;
      if (res.concat(added).some((q) => d2(q.centroid, dc.centroid) < 16)) continue;
      // next to the protein (any symmetry copy), as a bound ligand is
      let touch = 0; phash.query(dc.centroid, 5.0, () => { touch++; }); if (!touch) continue;
      const sa = siteAround(ctx, dc.centroid, { radius: opts.diffRadius || 7, level: opts.diffSiteLevel || 0.6 });
      if (!sa.site.points.length) continue;
      added.push(Object.assign(sa.site, { source: 'mFo-DFc', diffWeight: dc.weight }));
    }
    added.forEach((q, k) => { q.id = res.length + k + 1; res.push(q); });
  }
  return { sites: res, nBlobs: comps.length, level, pimg, phash, maskRadius: rMask };
}

/* A site around a given point (the view centre, or a blob the user picked): density above `level` within R,
 * outside the protein mask; waters within R are candidates for displacement. */
function siteAround(ctx, centre, opts = {}) {
  const { store, g2, ops } = ctx, cell = g2.cell, N = g2.N;
  const R = opts.radius || 7, level = opts.level != null ? opts.level : 0.8;
  const prot = [], wat = [];
  for (let i = 0; i < store.n; i++) (RF.WATERS.has(store.atoms[i].resName) ? wat : prot).push(i);
  const pos = (i) => [store.xyz[3 * i], store.xyz[3 * i + 1], store.xyz[3 * i + 2]];
  const pad = R + 10;
  const corners = []; for (const x of [-pad, pad]) for (const y of [-pad, pad]) for (const z of [-pad, pad]) corners.push(mv(cell.M, [centre[0] + x, centre[1] + y, centre[2] + z]));
  const flo = [0, 1, 2].map((r) => Math.min(...corners.map((c) => c[r]))), fhi = [0, 1, 2].map((r) => Math.max(...corners.map((c) => c[r])));
  const pimg = imagesInBox(prot.map(pos), cell, ops, flo, fhi).map((im) => ({ p: im.p, i: prot[im.i], ident: im.ident }));
  const wimg = imagesInBox(wat.map(pos), cell, ops, flo, fhi).map((im) => ({ p: im.p, i: wat[im.i], ident: im.ident }));
  const phash = spatialHash(pimg, 4);
  const rMask = Math.max(1.5, Math.min(2.1, 1.2 + 0.25 * (ctx.dmin || 2)));
  const cf = [0, 1, 2].map((r) => mv(cell.M, centre)[r] * N[r]);
  const ext = [0, 1, 2].map((r) => Math.ceil(R * Math.hypot(cell.M[3 * r], cell.M[3 * r + 1], cell.M[3 * r + 2]) * N[r]));
  const points = []; let sum = 0, peak = -Infinity, cx = 0, cy = 0, cz = 0, ws = 0;
  for (let k = Math.floor(cf[2] - ext[2]); k <= Math.ceil(cf[2] + ext[2]); k++) for (let j = Math.floor(cf[1] - ext[1]); j <= Math.ceil(cf[1] + ext[1]); j++) for (let i = Math.floor(cf[0] - ext[0]); i <= Math.ceil(cf[0] + ext[0]); i++) {
    const p = mv(cell.O, [i / N[0], j / N[1], k / N[2]]);
    if (d2(p, centre) > R * R) continue;
    const v = g2.at(i, j, k); if (v < level) continue;
    let masked = false; phash.query(p, rMask, () => { masked = true; }); if (masked) continue;
    points.push(p); sum += v; peak = Math.max(peak, v); const w = v - level + 0.2; cx += w * p[0]; cy += w * p[1]; cz += w * p[2]; ws += w;
  }
  // connected pieces of this density (so the score can ask how much of the blob the ligand sits in is explained)
  const sp = Math.max(...g2.spacing) * 1.45;
  const ph = spatialHash(points.map((p) => ({ p })), sp * 2), cl = new Int32Array(points.length).fill(-1);
  let ncl = 0;
  for (let i0 = 0; i0 < points.length; i0++) {
    if (cl[i0] >= 0) continue;
    cl[i0] = ncl; const st = [i0];
    while (st.length) { const q = st.pop(); ph.query(points[q], sp, (k) => { if (cl[k] < 0) { cl[k] = ncl; st.push(k); } }); }
    ncl++;
  }
  const centroid = ws > 0 ? [cx / ws, cy / ws, cz / ws] : centre.slice();
  let rg = 0; for (const p of points) rg += d2(p, centroid); rg = points.length ? Math.sqrt(rg / points.length) : 2;
  const waters = wimg.filter((w) => d2(w.p, centre) <= R * R).map((w) => ({ i: w.i, p: w.p }));
  let sd = 0, md = -Infinity; for (const p of points) { const v = ctx.gd.sampler.sample(p[0], p[1], p[2], null); sd += v; md = Math.max(md, v); }
  const voxel = g2.voxel;
  return { site: { id: opts.id || 1, cluster: cl, centroid, vol: points.length * voxel, peak, meanRho: points.length ? sum / points.length : 0, meanDiff: points.length ? sd / points.length : 0, maxDiff: md, contacts: 0, rg, points, waters, tether: opts.tether ? centre : null, tetherR: opts.tetherR, starts: opts.starts },
    phash, pimg, maskRadius: rMask };
}

// ------------------------------------------------------------------ scoring helpers
function clashEnergy(env, el, p, grad, kRep) {
  let E = 0;
  env.hash.query(p, 3.4, (k, dd) => {
    const e = env.items[k];
    const lim = RF.minContact(el, e.el, false, false);
    const d = Math.sqrt(dd) || 1e-6;
    if (d >= lim) return;
    const dv = lim - d; E += kRep * dv * dv;
    if (grad) { const f = 2 * kRep * dv / d; grad[0] += f * (p[0] - e.p[0]); grad[1] += f * (p[1] - e.p[1]); grad[2] += f * (p[2] - e.p[2]); }
  });
  return E;
}
function makeEnv(store, phash, pimg, centre, radius) {
  const items = [];
  phash.query(centre, radius, (k) => { const im = pimg[k]; items.push({ p: im.p, i: im.i, ident: im.ident, el: store.atoms[im.i].element, resName: store.atoms[im.i].resName }); });
  return { items, hash: spatialHash(items, 3.5) };
}
// rigid-body ascent of density with clash avoidance
function rigidFit(X, els, zs, R0, c0, sampler, env, opts) {
  const n = zs.length, cap = opts.cap || 2.5, kRep = opts.kRep || 1.5, Zs = zs.reduce((a, b) => a + b, 0);
  let R = R0.slice(), c = c0.slice();
  const place = (R, c) => { const P = new Array(n); for (let i = 0; i < n; i++) { const y = mv(R, [X[3 * i], X[3 * i + 1], X[3 * i + 2]]); P[i] = [y[0] + c[0], y[1] + c[1], y[2] + c[2]]; } return P; };
  const evalF = (P, F) => {
    let f = 0; const g = [0, 0, 0], gc = [0, 0, 0];
    for (let i = 0; i < n; i++) {
      const p = P[i];
      const rho = sampler.sample(p[0], p[1], p[2], g);
      if (rho < cap) { f += zs[i] * rho; if (F) { F[i][0] = zs[i] * g[0]; F[i][1] = zs[i] * g[1]; F[i][2] = zs[i] * g[2]; } }
      else { f += zs[i] * cap; if (F) F[i][0] = F[i][1] = F[i][2] = 0; }
      gc[0] = gc[1] = gc[2] = 0;
      const e = clashEnergy(env, els[i], p, F ? gc : null, kRep);
      f -= e * Zs / n;
      if (F) { F[i][0] -= gc[0] * Zs / n; F[i][1] -= gc[1] * Zs / n; F[i][2] -= gc[2] * Zs / n; }
    }
    return f / Zs;
  };
  let P = place(R, c), F = Array.from({ length: n }, () => [0, 0, 0]);
  let fx = evalF(P, F);
  let rg = 0; for (let i = 0; i < n; i++) rg += X[3 * i] ** 2 + X[3 * i + 1] ** 2 + X[3 * i + 2] ** 2; rg = Math.max(1, rg / n);
  let at = 0.25;
  for (let it = 0; it < (opts.iter || 40) && at > 1e-3; it++) {
    const ft = [0, 0, 0], tq = [0, 0, 0];
    for (let i = 0; i < n; i++) { ft[0] += F[i][0]; ft[1] += F[i][1]; ft[2] += F[i][2]; const t = crs(sub(P[i], c), F[i]); tq[0] += t[0]; tq[1] += t[1]; tq[2] += t[2]; }
    const sc = 1 / (Zs);
    let dc = [ft[0] * sc * at * n, ft[1] * sc * at * n, ft[2] * sc * at * n];
    let w = [tq[0] * sc * at * n / rg, tq[1] * sc * at * n / rg, tq[2] * sc * at * n / rg];
    const ld = Math.hypot(...dc), lw = Math.hypot(...w);
    if (ld > 0.5) dc = dc.map((v) => v * 0.5 / ld);
    if (lw > 0.3) w = w.map((v) => v * 0.3 / lw);
    const R2 = mm(axisAngle(w), R);
    let c2 = [c[0] + dc[0], c[1] + dc[1], c[2] + dc[2]];
    if (opts.tether) { const v = sub(c2, opts.tether.c), l = Math.hypot(...v); if (l > opts.tether.r) c2 = opts.tether.c.map((x, k) => x + v[k] * opts.tether.r / l); }
    const P2 = place(R2, c2), F2 = Array.from({ length: n }, () => [0, 0, 0]);
    const f2 = evalF(P2, F2);
    if (f2 > fx) { R = R2; c = c2; P = P2; F = F2; fx = f2; at *= 1.25; } else at *= 0.5;
  }
  return { R, c, f: fx, P };
}
function rsccOf(P, els, sampler2, g2, dmin) {
  const sig = Math.max(0.5, 0.225 * (dmin || 2)), R = Math.max(1.5, Math.min(3.0, 0.4 + 0.6 * (dmin || 2)));
  const cell = g2.cell, N = g2.N, s2 = 2 * sig * sig;
  let mn = [Infinity, Infinity, Infinity], mx = [-Infinity, -Infinity, -Infinity];
  for (const p of P) for (let r = 0; r < 3; r++) { mn[r] = Math.min(mn[r], p[r] - R); mx[r] = Math.max(mx[r], p[r] + R); }
  const corners = []; for (const x of [mn[0], mx[0]]) for (const y of [mn[1], mx[1]]) for (const z of [mn[2], mx[2]]) corners.push(mv(cell.M, [x, y, z]));
  const lo = [0, 1, 2].map((r) => Math.floor(Math.min(...corners.map((c) => c[r])) * N[r])), hi = [0, 1, 2].map((r) => Math.ceil(Math.max(...corners.map((c) => c[r])) * N[r]));
  const st = Math.max(1, Math.round(Math.cbrt((hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2]) / 30000)));
  let sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0, n = 0;
  for (let k = lo[2]; k <= hi[2]; k += st) for (let j = lo[1]; j <= hi[1]; j += st) for (let i = lo[0]; i <= hi[0]; i += st) {
    const p = mv(cell.O, [i / N[0], j / N[1], k / N[2]]);
    let inside = false, y = 0;
    for (let a = 0; a < P.length; a++) {
      const dd = d2(p, P[a]);
      if (dd <= R * R) inside = true;
      if (dd < 9 * sig * sig) y += (ZEL[els[a]] || 6) * Math.exp(-dd / s2);
    }
    if (!inside) continue;
    const x = g2.at(i, j, k);
    sx += x; sy += y; sxx += x * x; syy += y * y; sxy += x * y; n++;
  }
  if (n < 8) return null;
  const cov = sxy / n - (sx / n) * (sy / n), vx = sxx / n - (sx / n) ** 2, vy = syy / n - (sy / n) ** 2;
  return vx > 0 && vy > 0 ? cov / Math.sqrt(vx * vy) : null;
}
function rmsdPose(A, B) { let s = 0; for (let i = 0; i < A.length; i++) s += d2(A[i], B[i]); return Math.sqrt(s / A.length); }

/* The score: how well the pose explains the density, penalised for clashes and strain.
 *   fit       = clamp((RSCC − 0.3) / 0.65)            RSCC 0.3 → 0, 0.95 → 1
 *   coverage  = fraction of ligand atoms in ≥ 1σ 2mFo−DFc
 *   explained = fraction of the blob within 1.7 Å of a ligand atom
 *   score     = 100 · fit · √coverage · (0.4 + 0.6 · explained) · 0.8^(clashes > 0.8 Å) · strain factor */
function scorePose(m) {
  const fit = Math.max(0, Math.min(1, ((m.rscc == null ? 0 : m.rscc) - 0.3) / 0.65));
  const strain = m.bond > 0.04 || m.angle > 9 ? 0.75 : 1;
  const s = 100 * fit * Math.sqrt(Math.max(0, m.coverage)) * (0.4 + 0.6 * Math.max(0, Math.min(1, m.explained))) * Math.pow(0.8, m.severe) * strain;
  return Math.round(10 * s) / 10;
}
function verdictOf(score) { return score >= 60 ? 'likely' : score >= 40 ? 'possible' : 'unlikely'; } // calibrated: ≥60 was correct in 99% of poses (train set)

// ------------------------------------------------------------------ main entry
/* inp: {store (the model), map2 {data, N, cell}, mapd {data, N, cell}, ops, dmin,
 *       ligands: [{code, entry, coords?, name?}], opts: {maxSites, perSite, level}}
 * progress(fraction, text) */
function ligandSearch(inp, progress = () => {}) {
  const T0 = Date.now();
  const log = [];
  const L = (s) => log.push(s);
  const g2 = gridOf(inp.map2), gd = gridOf(inp.mapd);
  const store = inp.store, ops = inp.ops, dmin = inp.dmin || 2;
  const opts = Object.assign({}, inp.opts || {});
  // defaults calibrated on 60 curated SARS-CoV-2 / MERS Mpro complexes (Fragalysis); see README
  if (opts.nAnchors == null) opts.nAnchors = 24;
  if (opts.refinePerSite == null) opts.refinePerSite = 10;
  // a smoothed copy of 2mFo−DFc (Gaussian, σ 0.7 Å) for finding sites and for the coarse fit: blobs do not fall apart into
  // atom-sized pieces at high resolution, and the fit has a wider radius of convergence
  progress(0.01, 'Smoothing the map');
  const blurS = opts.blur != null ? opts.blur : Math.max(0, 0.9 - 0.15 * dmin);
  const gb = blurS > 0.05 ? gridOf(blurGrid(inp.map2, blurS)) : g2;
  progress(0.02, 'Building ligand conformers');
  const ligs = [];
  for (const lg of inp.ligands) {
    const tmpl = ligandTemplate(lg.code, lg.entry, lg.coords);
    const nRotB = torsionTree(tmpl).rot.length;
    const confs = generateConformers(tmpl, { max: nRotB <= 6 ? (opts.nConf || (tmpl.names.length <= 6 ? 3 : 12)) : 1 });
    const growConfs = confs.length >= 4 ? confs : generateConformers(tmpl, { max: 6, seed: 4321 });
    ligs.push({ tmpl, confs, growConfs });
    const tree = torsionTree(tmpl);
    L(`${lg.code}: ${tmpl.names.length} heavy atoms, ${tree.rot.length} rotatable bond${tree.rot.length === 1 ? '' : 's'}, ${tree.frags.length} rigid fragment${tree.frags.length === 1 ? '' : 's'} (largest ${Math.max(...tree.frags.map((f) => f.length))} atoms); geometry ${tmpl.xyz ? 'from the coordinates in the CIF' : 'built from the restraints'}. Fitted by anchor-and-grow (the largest fragments placed by a rigid search, then each rotatable bond scanned in 15° steps)${tree.rot.length <= 6 ? ` and as ${confs.length} whole-ligand conformers` : ''}.`);
  }
  progress(0.08, 'Searching the map for unmodelled density');
  const minAtoms = Math.min(...ligs.map((l) => l.tmpl.names.length));
  let fs;
  if (opts.local) {
    // local optimisation around a point the user chose (the ligand they placed by hand, or the view centre)
    const sa = siteAround({ store, g2: gb, gd, ops, dmin }, opts.local.centre, { radius: opts.local.radius || 9, level: 0.8, tether: true, tetherR: opts.local.tether || 4, starts: opts.local.starts });
    fs = { sites: [sa.site], phash: sa.phash, pimg: sa.pimg, nBlobs: 1, level: 0.8, maskRadius: sa.maskRadius };
    L(`Local fit around (${opts.local.centre.map((v) => v.toFixed(1)).join(', ')}): ${sa.site.vol.toFixed(0)} Å³ of density above 0.8σ within ${(opts.local.radius || 9)} Å, ${sa.site.waters.length} waters there.`);
  } else {
  fs = findSites({ store, g2: gb, gd, ops, dmin }, { level: opts.level || 1.0, vMin: Math.max(10, 3.5 * Math.min(minAtoms, 8)), maxSites: opts.maxSites || 8 });
  L(`Map search: ${fs.nBlobs} blobs above ${fs.level.toFixed(1)}σ in 2mFo−DFc${gb !== g2 ? ' (smoothed, σ ' + blurS.toFixed(2) + ' Å)' : ''} outside the protein (protein and symmetry mates masked at ${fs.maskRadius.toFixed(1)} Å; waters ignored); ${fs.sites.length} candidate site${fs.sites.length === 1 ? '' : 's'} kept.`);
  for (const s of fs.sites) L(`  site ${s.id}${s.source === 'mFo-DFc' ? ' (from a positive mFo−DFc peak)' : ''}: ${s.vol.toFixed(0)} Å³, ⟨2mFo−DFc⟩ ${s.meanRho.toFixed(2)}σ, peak mFo−DFc ${s.maxDiff.toFixed(1)}σ, ${s.waters.length} water${s.waters.length === 1 ? '' : 's'} inside, ${s.contacts} protein atoms within 4 Å.`);
  }
  const cands = [];
  const rng = MR.mulberry32(99);
  const nRot = opts.nRot || 100;
  const rots = Array.from({ length: nRot }, () => quatMat(randomQuat(rng)));
  let done = 0; const total = Math.max(1, fs.sites.length * ligs.length);
  for (const site of fs.sites) {
    for (const lg of ligs) {
      progress(0.1 + 0.85 * done / total, `Fitting ${lg.tmpl.code} into site ${site.id} of ${fs.sites.length}`);
      done++;
      const sctx = { store, g2, gd, dmin, phash: fs.phash, pimg: fs.pimg };
      cands.push(...growFit(lg, site, sctx, Object.assign({ rots, fitSampler: gb.sampler }, opts)));
      // fewer rotatable bonds: also try whole-ligand conformers (rigid search, then flexible fit)
      if (torsionTree(lg.tmpl).rot.length <= 6) cands.push(...fitAtSite(lg, site, sctx, Object.assign({ rots }, opts)));
    }
  }
  // rank; keep the best distinct poses per (ligand, site)
  cands.sort((a, b) => b.score - a.score);
  const out = [];
  for (const c of cands) {
    const same = out.filter((o) => o.code === c.code && o.site === c.site);
    if (same.length >= (opts.perSite || 2)) continue;
    if (same.some((o) => rmsdPose(o.xyz, c.xyz) < 1.0)) continue;
    out.push(c);
  }
  out.forEach((c, k) => { c.rank = k + 1; });
  L(`${out.length} candidate pose${out.length === 1 ? '' : 's'} scored in ${((Date.now() - T0) / 1000).toFixed(1)} s; best: ${out.length ? `${out[0].code} in site ${out[0].site}, score ${out[0].score.toFixed(0)} (RSCC ${out[0].rscc == null ? '—' : out[0].rscc.toFixed(2)})` : 'none'}.`);
  progress(1, 'Done');
  return { candidates: out, sites: fs.sites.map((s) => ({ id: s.id, centroid: s.centroid, vol: s.vol, meanRho: s.meanRho, maxDiff: s.maxDiff, contacts: s.contacts, waters: s.waters.map((w) => w.i) })), log };
}

// ------------------------------------------------------------------ torsion tree: rigid fragments joined by rotatable bonds
function torsionTree(tmpl) {
  if (tmpl._tree) return tmpl._tree;
  const { top } = ligandTopology(tmpl);
  const n = tmpl.names.length;
  const nb = Array.from({ length: n }, () => []);
  for (const b of top.bonds) { nb[b.i].push(b.j); nb[b.j].push(b.i); }
  const connectedWithout = (i, j) => { // is j reachable from i without the bond i-j?
    const seen = new Uint8Array(n); seen[i] = 1; const q = [i];
    while (q.length) { const x = q.pop(); for (const y of nb[x]) { if ((x === i && y === j) || seen[y]) continue; if (y === j) return true; seen[y] = 1; q.push(y); } }
    return false;
  };
  const planeOf = top.planes.map((p) => new Set(p.ids));
  // a bond inside a plane (both atoms have another neighbour in the same plane) cannot rotate; a substituent bond can
  const coplanar = (i, j) => planeOf.some((S) => S.has(i) && S.has(j) && nb[i].some((k) => k !== j && S.has(k)) && nb[j].some((k) => k !== i && S.has(k)));
  const rot = [];
  for (const b of top.bonds) {
    if (nb[b.i].length < 2 || nb[b.j].length < 2) continue;
    if (coplanar(b.i, b.j)) continue;
    if (connectedWithout(b.i, b.j)) continue;
    rot.push([b.i, b.j]);
  }
  const isRot = new Set(rot.map(([i, j]) => Math.min(i, j) + ',' + Math.max(i, j)));
  const frag = new Int32Array(n).fill(-1), frags = [];
  for (let s0 = 0; s0 < n; s0++) {
    if (frag[s0] >= 0) continue;
    const id = frags.length, list = [s0]; frag[s0] = id;
    for (let q = 0; q < list.length; q++) for (const y of nb[list[q]]) { if (frag[y] >= 0 || isRot.has(Math.min(list[q], y) + ',' + Math.max(list[q], y))) continue; frag[y] = id; list.push(y); }
    frags.push(list);
  }
  tmpl._tree = { nb, rot, frag, frags };
  return tmpl._tree;
}
// edges of the fragment tree in breadth-first order from an anchor fragment, with the atoms each torsion moves
function growOrder(tree, anchor) {
  const { nb, rot, frag, frags } = tree;
  const edges = [], seenF = new Set([anchor]), queue = [anchor];
  while (queue.length) {
    const f = queue.shift();
    for (const [i, j] of rot) {
      let a = -1, b = -1;
      if (frag[i] === f && !seenF.has(frag[j])) { a = i; b = j; } else if (frag[j] === f && !seenF.has(frag[i])) { a = j; b = i; } else continue;
      seenF.add(frag[b]); queue.push(frag[b]);
      // atoms on b's side of the bond
      const side = [], seen = new Uint8Array(nb.length); seen[a] = 1; seen[b] = 1; side.push(b);
      for (let q = 0; q < side.length; q++) for (const y of nb[side[q]]) if (!seen[y]) { seen[y] = 1; side.push(y); }
      edges.push({ a, b, side, fa: frag[a], fb: frag[b] });
    }
  }
  // atoms whose position is fixed once a torsion is set: the child fragment, plus the first atom of every bond
  // leaving it (that atom sits on the axis of the next torsion, so only this one moves it)
  const placedBy = (fragId) => { const S = new Set(frags[fragId]); for (const e of edges) if (e.fa === fragId) S.add(e.b); return S; };
  const anchorAtoms = Array.from(placedBy(anchor));
  const placed = new Set(anchorAtoms);
  for (const e of edges) { e.newAtoms = Array.from(placedBy(e.fb)).filter((i) => !placed.has(i)); for (const i of e.newAtoms) placed.add(i); }
  edges.anchorAtoms = anchorAtoms;
  return edges;
}
function rotateSide(x, a, b, side, ang) {
  const A = [x[3 * a], x[3 * a + 1], x[3 * a + 2]], ax = sub([x[3 * b], x[3 * b + 1], x[3 * b + 2]], A), l = Math.hypot(...ax) || 1;
  const R = axisAngle([ax[0] / l * ang, ax[1] / l * ang, ax[2] / l * ang]);
  for (const k of side) {
    const v = mv(R, [x[3 * k] - A[0], x[3 * k + 1] - A[1], x[3 * k + 2] - A[2]]);
    x[3 * k] = v[0] + A[0]; x[3 * k + 1] = v[1] + A[1]; x[3 * k + 2] = v[2] + A[2];
  }
}
/* Anchor and grow: place the largest rigid fragment by a rigid-body search of the density, then add the rest
 * of the ligand one rotatable bond at a time (torsion scan, beam search). Only the map and the dictionary are used. */
function growFit(lg, site, ctx, opts) {
  const { store, g2, gd, dmin } = ctx;
  const tmpl = lg.tmpl, tree = torsionTree(tmpl), { top } = ligandTopology(tmpl);
  const els = tmpl.els, zs = els.map((e) => ZEL[e] || 6), n = els.length;
  // bases: valid conformers (bond lengths, angles, rings and chirality from the dictionary) whose rigid fragments differ
  // in shape — saturated and spiro rings have several puckers, and the anchor must be placed with the right one
  const gconfs = lg.growConfs || lg.confs, bigFrags = tree.frags.filter((f) => f.length >= 5);
  const bases = [gconfs[0].xyz];
  for (const c of gconfs) { if (bases.length >= (opts.nBase || 3)) break; if (bases.every((b) => bigFrags.some((f) => drmsOf(b, c.xyz, f) > (opts.baseDiff || 0.12)))) bases.push(c.xyz); }
  let lr = 0; for (const base of bases) for (let i = 0; i < n; i++) lr = Math.max(lr, Math.hypot(base[3 * i], base[3 * i + 1], base[3 * i + 2]));
  const env = makeEnv(store, ctx.phash, ctx.pimg, site.centroid, site.rg + lr + 6);
  const sampler = opts.fitSampler || g2.sampler;
  const kRep = 1.5;
  // density cap: just above the strong end of this site's density, so that the fit prefers the strongest features
  // without letting one very strong peak dominate
  const dens = site.points.map((p) => sampler.sample(p[0], p[1], p[2], null)).sort((a, b) => a - b);
  const cap = opts.cap || Math.max(2.5, 1.2 * (dens.length ? dens[Math.floor(0.75 * (dens.length - 1))] : 2.5));
  const atomScore = (x, i) => {
    const p = [x[3 * i], x[3 * i + 1], x[3 * i + 2]];
    const rho = sampler.sample(p[0], p[1], p[2], null);
    return zs[i] * Math.min(rho, cap) - 6 * clashEnergy(env, els[i], p, null, kRep);
  };
  const intraClash = (x, placed, newAtoms) => {
    let e = 0;
    for (const i of newAtoms) for (const j of placed) {
      if (i === j || top.excl.has(top.exclKey(i, j))) continue;
      const dd = (x[3 * i] - x[3 * j]) ** 2 + (x[3 * i + 1] - x[3 * j + 1]) ** 2 + (x[3 * i + 2] - x[3 * j + 2]) ** 2;
      if (dd < 7.84) e += 8 * (2.8 - Math.sqrt(dd)) ** 2;
    }
    return e;
  };
  // anchors: the largest fragments (up to two)
  const fragsBySize = tree.frags.map((f, k) => ({ k, n: f.length })).sort((a, b) => b.n - a.n);
  const anchors = fragsBySize.filter((x, k) => k === 0 || (k < 3 && x.n >= 4)).map((x) => x.k);
  // start points: the strongest local maxima of the site density, plus its centre
  const pts = site.points.map((p) => ({ p, v: sampler.sample(p[0], p[1], p[2], null) })).sort((a, b) => b.v - a.v);
  const starts = site.starts ? site.starts.slice() : [site.centroid];
  const sp = opts.startSpacing || 1.3;
  for (const q of pts) { if (starts.length >= (opts.nStarts || 40)) break; if (starts.every((s0) => d2(s0, q.p) > sp * sp)) starts.push(q.p); }
  const rots = opts.rots.slice(0, opts.nRotAnchor || 30);
  const finals = [];
  for (const base of bases) for (const fk of anchors) {
    const fa = tree.frags[fk];
    // fragment coordinates about the fragment centre
    const fc = [0, 1, 2].map((r) => fa.reduce((s0, i) => s0 + base[3 * i + r], 0) / fa.length);
    const X = new Float64Array(3 * fa.length); fa.forEach((i, k) => { X[3 * k] = base[3 * i] - fc[0]; X[3 * k + 1] = base[3 * i + 1] - fc[1]; X[3 * k + 2] = base[3 * i + 2] - fc[2]; });
    const fEls = fa.map((i) => els[i]), fZ = fa.map((i) => zs[i]);
    const placements = [];
    for (const c0 of starts) for (const R0 of rots) {
      const r = rigidFit(X, fEls, fZ, R0, c0, sampler, env, { iter: 25, cap, tether: { c: c0, r: 1.5 } });
      placements.push(r);
    }
    placements.sort((a, b) => b.f - a.f);
    const keep = [];
    for (const r of placements) { if (keep.length >= (opts.nAnchors || 12)) break; if (keep.every((q) => rmsdPose(q.P, r.P) > 0.6)) keep.push(r); }
    if (opts.debug) opts.debug('anchor', fk, keep, placements);
    if (opts.forceAnchor) { keep.length = 0; keep.push(opts.forceAnchor(fk, fc)); }
    const edges = growOrder(tree, fk);
    // initial states: whole ligand moved rigidly with the anchor
    let states = keep.map((r) => {
      const x = new Float64Array(3 * n);
      for (let i = 0; i < n; i++) { const y = mv(r.R, [base[3 * i] - fc[0], base[3 * i + 1] - fc[1], base[3 * i + 2] - fc[2]]); x[3 * i] = y[0] + r.c[0]; x[3 * i + 1] = y[1] + r.c[1]; x[3 * i + 2] = y[2] + r.c[2]; }
      let sc = 0; for (const i of edges.anchorAtoms) sc += atomScore(x, i);
      return { x, sc, placed: edges.anchorAtoms.slice() };
    });
    const nTor = opts.nTor || 24, beam = opts.beam || 24;
    for (const e of edges) {
      const next = [];
      for (const st of states) {
        for (let t = 0; t < nTor; t++) {
          const x = Float64Array.from(st.x);
          if (t) rotateSide(x, e.a, e.b, e.side, 2 * Math.PI * t / nTor);
          let sc = st.sc; for (const i of e.newAtoms) sc += atomScore(x, i);
          sc -= intraClash(x, st.placed, e.newAtoms);
          next.push({ x, sc, placed: st.placed.concat(e.newAtoms) });
        }
      }
      next.sort((a, b) => b.sc - a.sc);
      states = [];
      for (const st of next) {
        if (states.length >= beam) break;
        let dup = false;
        for (const q of states) { let s0 = 0; for (const i of st.placed) s0 += (st.x[3 * i] - q.x[3 * i]) ** 2 + (st.x[3 * i + 1] - q.x[3 * i + 1]) ** 2 + (st.x[3 * i + 2] - q.x[3 * i + 2]) ** 2; if (s0 / st.placed.length < 0.25) { dup = true; break; } }
        if (!dup) states.push(st);
      }
    }
    for (const st of states) finals.push({ x: st.x, sc: st.sc, anchor: fk, base: bases.indexOf(base) });
  }
  finals.sort((a, b) => b.sc - a.sc);
  if (opts.debug) opts.debug('finals', finals);
  const P = (x) => { const o = []; for (let i = 0; i < n; i++) o.push([x[3 * i], x[3 * i + 1], x[3 * i + 2]]); return o; };
  const sel = [];
  for (const f of finals) { if (sel.length >= (opts.refinePerSite || 6)) break; const pf = P(f.x); if (sel.every((q) => rmsdPose(q.P, pf) > 1.0)) sel.push({ P: pf, sc: f.sc }); }
  const out = [];
  for (const p of sel) {
    const fin = flexibleFit(tmpl, p.P, store, env, g2, dmin, opts);
    const m = poseMetrics(fin.P, els, g2, gd, env, site, dmin, store);
    Object.assign(m, { bond: fin.bond, angle: fin.angle });
    m.score = scorePose(m); m.verdict = verdictOf(m.score);
    out.push({ code: tmpl.code, site: site.id, siteVol: site.vol, siteDiff: site.maxDiff, conformer: -1, rigid: p.sc, xyz: fin.P.map((q) => q.map((v) => +v.toFixed(3))), names: tmpl.names, els, ...m });
  }
  return out;
}

// every conformer from many orientations and starts → rigid fit → best distinct poses → flexible fit → metrics
function fitAtSite(lg, site, ctx, opts) {
  const { store, g2, gd, dmin } = ctx;
  const els = lg.tmpl.els, zs = els.map((e) => ZEL[e] || 6), n = els.length;
  let lr = 0; for (const c of lg.confs) for (let i = 0; i < n; i++) lr = Math.max(lr, Math.hypot(c.xyz[3 * i], c.xyz[3 * i + 1], c.xyz[3 * i + 2]));
  const env = makeEnv(store, ctx.phash, ctx.pimg, site.centroid, site.rg + lr + 6);
  const starts = site.starts ? site.starts.slice() : [site.centroid];
  if (!site.starts && site.rg > 2.2) {
    const far = site.points.reduce((b, p) => (d2(p, site.centroid) > d2(b, site.centroid) ? p : b), site.points[0]);
    const dir = sub(far, site.centroid), l = Math.hypot(...dir) || 1;
    const sh = Math.min(site.rg, Math.max(0, site.rg - lr * 0.6));
    if (sh > 0.6) { starts.push(site.centroid.map((v, r) => v + dir[r] / l * sh)); starts.push(site.centroid.map((v, r) => v - dir[r] / l * sh)); }
  }
  const cap = opts.cap || Math.max(2.5, 1.3 * site.meanRho);
  const sampler = opts.fitSampler || g2.sampler;
  const poses = [];
  lg.confs.forEach((cf, ci) => {
    for (const c0 of starts) for (const R0 of opts.rots) {
      const r = rigidFit(cf.xyz, els, zs, R0, c0, sampler, env, { iter: 30, cap, tether: site.tether ? { c: site.tether, r: site.tetherR || 3 } : null });
      poses.push({ ci, R: r.R, c: r.c, f: r.f, P: r.P });
    }
  });
  poses.sort((a, b) => b.f - a.f);
  const sel = [];
  for (const p of poses) { if (sel.length >= (opts.refinePerSite || 4)) break; if (sel.every((q) => rmsdPose(q.P, p.P) > 1.0)) sel.push(p); }
  for (const p of sel) { const r = rigidFit(lg.confs[p.ci].xyz, els, zs, p.R, p.c, sampler, env, { iter: 80, cap, tether: site.tether ? { c: site.tether, r: site.tetherR || 3 } : null }); Object.assign(p, r); }
  const out = [];
  for (const p of sel) {
    const fin = flexibleFit(lg.tmpl, p.P, store, env, g2, dmin, opts);
    const m = poseMetrics(fin.P, els, g2, gd, env, site, dmin, store);
    Object.assign(m, { bond: fin.bond, angle: fin.angle });
    m.score = scorePose(m); m.verdict = verdictOf(m.score);
    out.push({ code: lg.tmpl.code, site: site.id, siteVol: site.vol, siteDiff: site.maxDiff, conformer: p.ci, rigid: p.f, xyz: fin.P.map((q) => q.map((v) => +v.toFixed(3))), names: lg.tmpl.names, els, ...m });
  }
  return out;
}
// flexible real-space refinement of a pose against 2mFo−DFc with the ligand restraints and the protein as a fixed wall
function flexibleFit(tmpl, P, store, env, g2, dmin, opts) {
  const n = P.length;
  const recs = atomRecords(tmpl, Float64Array.from(P.flat()), 'Z', 1);
  let seq = 1;
  for (const e of env.items) {
    const a = store.atoms[e.i];
    recs.push({ het: true, name: a.name, rawName: null, altLoc: ' ', resName: 'ENV', chain: '~', resSeq: seq++, iCode: ' ', x: e.p[0], y: e.p[1], z: e.p[2], occ: 1, b: 20, element: a.element, charge: '', aniso: null, segId: '' });
  }
  const st = RF.buildStore({ atoms: recs }, { log: () => {} });
  const top = RF.buildTopology(st, { log: () => {}, userLib: { [tmpl.code]: tmpl.entry } });
  const moving = Array.from({ length: n }, (_, i) => i);
  if (opts.fitSampler && opts.fitSampler !== g2.sampler) RF.rsrSession(st, top, opts.fitSampler, moving, { wMap: opts.wMap || 4 }).step(40); // smooth map first
  const ses = RF.rsrSession(st, top, g2.sampler, moving, { wMap: opts.wMap || 4 });
  ses.step(opts.flexIter || 100);
  const s = ses.stats();
  const out = []; for (let i = 0; i < n; i++) out.push([st.xyz[3 * i], st.xyz[3 * i + 1], st.xyz[3 * i + 2]]);
  return { P: out, bond: s.bond, angle: s.angle };
}
function poseMetrics(P, els, g2, gd, env, site, dmin, store) {
  const n = P.length;
  let rho = 0, cov = 0, dif = 0;
  for (const p of P) { const v = g2.sampler.sample(p[0], p[1], p[2], null); rho += v; if (v >= 1) cov++; dif += gd.sampler.sample(p[0], p[1], p[2], null); }
  const rscc = rsccOf(P, els, g2.sampler, g2, dmin);
  // blob explained
  let ex = 0, denom = site.points.length;
  const inLig = site.points.map((q) => P.some((p) => d2(p, q) <= 1.7 * 1.7));
  if (site.cluster) { // only the pieces of density the ligand sits in
    const touched = new Set(); site.points.forEach((q, k) => { if (P.some((p) => d2(p, q) <= 1.0)) touched.add(site.cluster[k]); });
    denom = 0; site.points.forEach((q, k) => { if (touched.has(site.cluster[k])) { denom++; if (inLig[k]) ex++; } });
  } else for (const v of inLig) if (v) ex++;
  // contacts
  let severe = 0, worst = 0, hb = 0; const hbSet = new Set(), envNear = new Set();
  P.forEach((p, a) => {
    env.hash.query(p, 4.0, (k, dd) => {
      const e = env.items[k], d = Math.sqrt(dd);
      envNear.add(k);
      const lim = RF.minContact(els[a], e.el, false, false);
      if (d < lim - 0.8) severe++;
      worst = Math.max(worst, lim - d);
      if (POLAR.has(els[a]) && POLAR.has(e.el) && d >= 2.5 && d <= 3.3) hbSet.add(a + ':' + k);
    });
  });
  hb = hbSet.size;
  // waters that the ligand displaces (any symmetry copy inside the site, or clashing with a ligand atom)
  const remove = new Set();
  for (const w of site.waters) {
    for (let a = 0; a < n; a++) {
      const lim = RF.minContact(els[a], 'O', false, true) - 0.1;
      if (d2(P[a], w.p) < lim * lim) { remove.add(w.i); break; }
    }
  }
  // B estimate from protein atoms nearby
  let bs = 0, bn = 0; for (const k of envNear) { const i = env.items[k].i; bs += RF.bIso(store.U, i); bn++; }
  return { rscc, meanRho: rho / n, coverage: cov / n, meanDiff: dif / n, explained: ex / Math.max(1, denom), severe, worstOverlap: Math.max(0, worst), hbonds: hb,
    contacts: envNear.size, removeWaters: Array.from(remove), bEstimate: bn ? bs / bn : 30 };
}

/* worker entry: {pdb, map2, mapd, ops, dmin, ligands: [{code, cif?}]} */
function ligandWorker(d, post) {
  try {
    const store = RF.buildStore(RF.parseModel(d.pdb), { log: () => {} });
    const lib = {};
    const coords = {};
    for (const t of d.dicts || []) { try { Object.assign(lib, RF.parseUserDictionary(t.text)); Object.assign(coords, cifLigandCoords(t.text)); } catch (e) { /* ignore */ } }
    const ligands = d.codes.map((code) => {
      const entry = lib[code] || (RF.LIB || {})[code];
      if (!entry) throw new Error('No restraint dictionary for ' + code + '.');
      return { code, entry, coords: coords[code] };
    });
    const res = ligandSearch({ store, map2: d.map2, mapd: d.mapd, ops: d.ops, dmin: d.dmin, ligands, opts: d.opts || {} }, (f, s) => post({ type: 'progress', f, s }));
    post({ type: 'done', res });
  } catch (err) { post({ type: 'error', message: err && err.message ? err.message : String(err), stack: err && err.stack }); }
}

RF.cifLigandCoords = cifLigandCoords;
RF.ligandTemplate = ligandTemplate;
RF.generateConformers = generateConformers;
RF._treeStart = treeStart; RF._confE = conformerEnergy;
RF.findSites = findSites; RF._flexibleFit = flexibleFit; RF._blurGrid = blurGrid; RF._rigidFit = rigidFit; RF._rsccOf = rsccOf; RF._growFit = growFit; RF._torsionTree = torsionTree; RF._siteAround = siteAround; RF._fitAtSite = fitAtSite; RF._rots = (n, seed) => { const rng = MR.mulberry32(seed || 99); return Array.from({ length: n }, () => quatMat(randomQuat(rng))); }; RF._gridOf = gridOf; RF._poseMetrics = poseMetrics; RF._flexibleFit = flexibleFit; RF._makeEnv = makeEnv; RF._scorePose = scorePose; RF._rigidFit = rigidFit;
RF.ligandSearch = ligandSearch;
RF._lig = { gridOf, blurGrid, findSites, siteAround, makeEnv, flexibleFit, poseMetrics, scorePose, torsionTree, generateConformers, ligandTemplate, rigidFit, growFit, fitAtSite, quatMat, randomQuat }; // internals, for tests
RF.ligandWorker = ligandWorker;
RF.ligandAtomRecords = atomRecords;
RF.scoreLigandPose = scorePose;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — data statistics (completeness, I/σ, Wilson B) and the publication "Table 1". */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});
const MR = root.MR;

// outer shell: the highest-resolution tenth of the reciprocal-space volume between dmax and dmin
function outerShell(dmax, dmin, nShells = 10) {
  const s3hi = Math.pow(1 / dmin, 3), s3lo = Math.pow(1 / dmax, 3);
  const s = Math.cbrt(s3hi - (s3hi - s3lo) / nShells);
  return { dlo: 1 / s, dhi: dmin, s2lo: s * s, s2hi: 1 / (dmin * dmin) };
}
function isAbsent(h, ops) {
  for (const op of ops) {
    const S = op.R;
    const a = S[0] * h[0] + S[3] * h[1] + S[6] * h[2], b = S[1] * h[0] + S[4] * h[1] + S[7] * h[2], c = S[2] * h[0] + S[5] * h[1] + S[8] * h[2];
    if (Math.abs(a - h[0]) < 1e-6 && Math.abs(b - h[1]) < 1e-6 && Math.abs(c - h[2]) < 1e-6) {
      const ph = h[0] * op.t[0] + h[1] * op.t[1] + h[2] * op.t[2];
      if (Math.abs(ph - Math.round(ph)) > 1e-3) return true;
    }
  }
  return false;
}
/* completeness and ⟨I/σ(I)⟩ overall and in the outer shell, from the reflections in the refinement range */
function dataStatistics(data) {
  const sh = outerShell(data.dmax, data.dmin);
  const s2max = 1 / (data.dmin * data.dmin) * (1 + 1e-6), s2min = 1 / (data.dmax * data.dmax) * (1 - 1e-6);
  const list = MR.enumerateAsu(data.cell, data.ops, data.dmin * (1 - 1e-6));
  const MT = MR.M3.T(data.cell.M);
  let nExp = 0, nExpOut = 0;
  for (const h of list) {
    const q = MR.M3.vec(MT, h), s2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
    if (s2 < s2min || s2 > s2max || isAbsent(h, data.ops)) continue;
    nExp++; if (s2 >= sh.s2lo) nExpOut++;
  }
  let nObs = 0, nObsOut = 0, is = 0, nis = 0, isO = 0, nisO = 0;
  const intens = data.choice.intensity;
  for (const e of data.allRows) {
    if (e.absent || !isFinite(e.obs) || e.s2 < s2min || e.s2 > s2max) continue;
    if (!intens && e.obs <= 0) continue;
    nObs++; const out = e.s2 >= sh.s2lo; if (out) nObsOut++;
    if (isFinite(e.sig) && e.sig > 0) {
      const v = intens ? e.obs / e.sig : e.obs / (2 * e.sig);
      is += v; nis++; if (out) { isO += v; nisO++; }
    }
  }
  return {
    nExpected: nExp, nObs, completeness: 100 * nObs / Math.max(1, nExp), ioversig: nis ? is / nis : null, ioversigFrom: intens ? 'intensities' : 'amplitudes (F/2σF)',
    outer: { dlo: sh.dlo, dhi: sh.dhi, n: nObsOut, nExpected: nExpOut, completeness: 100 * nObsOut / Math.max(1, nExpOut), ioversig: nisO ? isO / nisO : null },
  };
}
/* Wilson B: slope of ln⟨F²/(ε Σf²)⟩ against s² between 4.5 Å (or lower resolution for poor data) and dmin */
function wilsonB(data, store) {
  const nOps = data.ops.length;
  const comp = new Map();
  for (let i = 0; i < store.n; i++) { const el = RF.IT92[store.atoms[i].element] ? store.atoms[i].element : 'C'; comp.set(el, (comp.get(el) || 0) + store.occ[i] * store.occ[i]); }
  const dStart = Math.max(4.5, data.dmin + 1.0);
  const s2a = 1 / (dStart * dStart);
  const idx = []; for (let r = 0; r < data.n; r++) if (data.s2[r] >= s2a) idx.push(r);
  if (idx.length < 200) return null;
  idx.sort((a, b) => data.s2[a] - data.s2[b]);
  const nb = Math.max(4, Math.min(20, Math.floor(idx.length / 300)));
  const X = [], Y = [];
  for (let b = 0; b < nb; b++) {
    const part = idx.slice(Math.floor(b * idx.length / nb), Math.floor((b + 1) * idx.length / nb));
    let sx = 0, sy = 0;
    for (const r of part) {
      let sf = 0; for (const [el, n] of comp) { const f = RF.formFactor(el, data.s2[r]); sf += n * f * f; }
      sy += data.F[r] * data.F[r] / (data.eps[r] * nOps * sf); sx += data.s2[r];
    }
    X.push(sx / part.length); Y.push(Math.log(sy / part.length));
  }
  const mx = X.reduce((a, b) => a + b, 0) / X.length, my = Y.reduce((a, b) => a + b, 0) / Y.length;
  let num = 0, den = 0; for (let k = 0; k < X.length; k++) { num += (X[k] - mx) * (Y[k] - my); den += (X[k] - mx) ** 2; }
  const slope = num / den;
  return -2 * slope;
}
function rotamerOutliers(store, top) {
  const out = { n: 0, outliers: 0, list: [] };
  if (!RF.nearestRotamer) return out;
  for (const r of top.residues) {
    if (!RF.AA.has(r.resName) || !RF.rotamersOf || !RF.rotamersOf(r.resName).length) continue;
    const pm = {};
    for (const i of r.atoms) { const a = store.atoms[i]; if ((a.altLoc === ' ' || a.altLoc === 'A') && !pm[a.name]) pm[a.name] = [store.xyz[3 * i], store.xyz[3 * i + 1], store.xyz[3 * i + 2]]; }
    const nr = RF.nearestRotamer(r.resName, pm);
    if (!nr) continue;
    out.n++;
    if (nr.rms > 40) { out.outliers++; if (out.list.length < 50) out.list.push(r.resName + ' ' + r.chain + r.resSeq); }
  }
  return out;
}
const fmt = (v, d) => (v == null || !isFinite(v) ? '' : Number(v).toFixed(d));
const thou = (n) => String(n).replace(/\B(?=(\d{3})+(?!\d))/g, ',');
/* Table 1 from a finished refinement (the object returned by RF.refine) */
function table1(o) {
  const d = o.data, st = o.store, top = o.top;
  const ds = d.stats || dataStatistics(d);
  const sh = outerShell(d.dmax, d.dmin);
  // R in the outer shell
  let nw = 0, dw = 0, nf = 0, df = 0, cw = 0, cf = 0;
  for (let r = 0; r < d.n; r++) {
    if (d.s2[r] < sh.s2lo) continue;
    const fa = Math.hypot(o.S.Fmod[2 * r], o.S.Fmod[2 * r + 1]), dd = Math.abs(d.F[r] - fa);
    if (d.free[r]) { nf += dd; df += d.F[r]; cf++; } else { nw += dd; dw += d.F[r]; cw++; }
  }
  // composition
  const cat = (i) => { const a = st.atoms[i]; return RF.WATERS.has(a.resName) ? 'water' : RF.AA.has(a.resName) ? 'protein' : RF.NUC.has(a.resName) ? 'nucleic' : 'ligand'; };
  const C = { protein: [], nucleic: [], ligand: [], water: [] };
  for (let i = 0; i < st.n; i++) C[cat(i)].push(RF.bIso(st.U, i));
  const mean = (a) => (a.length ? a.reduce((x, y) => x + y, 0) / a.length : null);
  const ligCodes = new Map(); for (const r of top.residues) if (!RF.WATERS.has(r.resName) && !RF.AA.has(r.resName) && !RF.NUC.has(r.resName)) ligCodes.set(r.resName, (ligCodes.get(r.resName) || 0) + 1);
  const nProtRes = top.residues.filter((r) => RF.AA.has(r.resName)).length;
  const rama = o.rama, rot = rotamerOutliers(st, top);
  const p = d.cell.params;
  const io = ds.ioversig != null ? `${fmt(ds.ioversig, 1)} (${fmt(ds.outer.ioversig, 1)})` : '';
  const f = o.final;
  const nAni = st.aniso.reduce((a, b) => a + b, 0);
  const wB = ds.wilsonB != null ? ds.wilsonB : (() => { try { return wilsonB(d, st); } catch (e) { return null; } })();
  const rows = [
    { section: 'Data collection' },
    { label: 'Wavelength (Å)', value: '', fill: true },
    { label: 'Space group', value: d.spgName },
    { label: 'Cell dimensions' },
    { label: 'a, b, c (Å)', value: p.slice(0, 3).map((v) => v.toFixed(2)).join(', '), indent: 1 },
    { label: 'α, β, γ (°)', value: p.slice(3).map((v) => (Math.abs(v - Math.round(v)) < 0.005 ? Math.round(v).toFixed(0) : v.toFixed(2))).join(', '), indent: 1 },
    { label: 'Resolution (Å)', value: `${d.dmax.toFixed(2)}–${d.dmin.toFixed(2)} (${sh.dlo.toFixed(2)}–${sh.dhi.toFixed(2)})` },
    { label: 'R<sub>merge</sub>', text: 'Rmerge', value: '', fill: true },
    { label: 'R<sub>pim</sub>', text: 'Rpim', value: '', fill: true },
    { label: 'CC<sub>1/2</sub>', text: 'CC1/2', value: '', fill: true },
    { label: 'I / σI', value: io, mark: ds.ioversig != null && !d.choice.intensity ? 'a' : '' },
    { label: 'Completeness (%)', value: `${fmt(ds.completeness, 1)} (${fmt(ds.outer.completeness, 1)})` },
    { label: 'Multiplicity', value: '', fill: true },
    { label: 'Unique reflections', value: `${thou(ds.nObs)} (${thou(ds.outer.n)})` },
    { label: 'Wilson B-factor (Å²)', value: wB != null ? fmt(wB, 1) : '' },
    { section: 'Refinement' },
    { label: 'Resolution (Å)', value: `${d.dmax.toFixed(2)}–${d.dmin.toFixed(2)} (${sh.dlo.toFixed(2)}–${sh.dhi.toFixed(2)})` },
    { label: 'No. reflections (work / free)', value: `${thou(d.nWork)} / ${thou(d.nFree)}` },
    { label: 'R<sub>work</sub> / R<sub>free</sub>', text: 'Rwork / Rfree', value: `${f.rwork.toFixed(3)} / ${f.rfree.toFixed(3)} (${(nw / dw).toFixed(3)} / ${df ? (nf / df).toFixed(3) : '—'})` },
    { label: 'No. non-hydrogen atoms' },
    { label: 'Protein', value: thou(C.protein.length), indent: 1, skip: !C.protein.length },
    { label: 'Nucleic acid', value: thou(C.nucleic.length), indent: 1, skip: !C.nucleic.length },
    { label: 'Ligand/ion', value: thou(C.ligand.length) + (ligCodes.size ? ` (${Array.from(ligCodes).map(([c, k]) => (k > 1 ? k + ' ' : '') + c).join(', ')})` : ''), indent: 1 },
    { label: 'Water', value: thou(C.water.length), indent: 1 },
    { label: 'B-factors (Å²)' },
    { label: 'Protein', value: fmt(mean(C.protein), 1), indent: 1, skip: !C.protein.length },
    { label: 'Nucleic acid', value: fmt(mean(C.nucleic), 1), indent: 1, skip: !C.nucleic.length },
    { label: 'Ligand/ion', value: C.ligand.length ? fmt(mean(C.ligand), 1) : '—', indent: 1 },
    { label: 'Water', value: C.water.length ? fmt(mean(C.water), 1) : '—', indent: 1 },
    { label: 'R.m.s. deviations' },
    { label: 'Bond lengths (Å)', value: f.bond.toFixed(3), indent: 1 },
    { label: 'Bond angles (°)', value: f.angle.toFixed(2), indent: 1 },
    { label: 'Ramachandran plot (%)', skip: !rama.n },
    { label: 'Favoured', value: rama.n ? fmt(100 * rama.core / rama.n, 1) : '', indent: 1, skip: !rama.n },
    { label: 'Allowed', value: rama.n ? fmt(100 * rama.allowed / rama.n, 1) : '', indent: 1, skip: !rama.n },
    { label: 'Outliers', value: rama.n ? fmt(100 * rama.outlier / rama.n, 1) : '', indent: 1, skip: !rama.n },
    { label: 'Rotamer outliers (%)', value: rot.n ? fmt(100 * rot.outliers / rot.n, 1) : '', mark: 'b', skip: !rot.n },
    { label: 'NCS', value: o.ncs ? `torsion restraints (${o.ncs.groups.map((g) => g.join('/')).join(', ')})` : '', skip: !o.ncs },
    { label: 'ADP model', value: nAni ? `mixed, ${thou(nAni)} anisotropic atoms` : 'isotropic' },
  ].filter((r) => !r.skip);
  const notes = [
    `Values in parentheses are for the highest-resolution shell (${sh.dlo.toFixed(2)}–${sh.dhi.toFixed(2)} Å, the outer tenth of reciprocal space).`,
    'Wavelength, Rmerge, Rpim, CC1/2 and multiplicity need the unmerged data; copy them from the data-processing log into the empty cells.',
  ];
  if (ds.ioversig != null && !d.choice.intensity) notes.push('a I/σI estimated from the merged amplitudes as F/(2σF).');
  if (rot.n) notes.push('b Side chains whose χ angles are more than 40° (r.m.s.) from every rotamer in the GeoStd library.');
  notes.push(`Refined with Sextant Refine ${RF.VERSION} (maximum-likelihood amplitude target, flat bulk solvent, ${o.mode === 'iso' ? 'isotropic' : 'mixed isotropic/anisotropic'} ADPs; ${thou(d.nFree)} test reflections, ${(100 * d.nFree / d.n).toFixed(1)}% of the data). No hydrogens were modelled; run MolProbity for the clashscore.`);
  if (o.tls && o.tls.groups.length) rows[rows.length - 1].value = `TLS (${o.tls.groups.length} group${o.tls.groups.length > 1 ? 's' : ''}) + isotropic residual`;
  else if (nAni && o.mode !== 'iso') rows[rows.length - 1].value = `${nAni === st.n - C.water.length ? 'anisotropic' : 'mixed'}, ${thou(nAni)} of ${thou(st.n)} atoms anisotropic`;
  return { title: 'Table 1 Data collection and refinement statistics', column: (o.modelName || 'Model').replace(/\.[^.]+$/, '').replace(/_edited$/, ''), rows, notes: notes.map((t) => (/^[ab] /.test(t) ? { mark: t[0], text: t.slice(2) } : { mark: '', text: t })), outerLabel: `${sh.dlo.toFixed(2)}–${sh.dhi.toFixed(2)} Å`, rotamers: rot, data: ds };
}

RF.outerShell = outerShell;
RF.dataStatistics = dataStatistics;
RF.wilsonB = wilsonB;
RF.table1 = table1;
RF.rotamerOutliers = rotamerOutliers;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant lab tools — sequence support shared by Sextant Refine (X-ray) and Sextant Refine EM:
 * reading sequences (FASTA, or _entity_poly of an mmCIF model), assigning a sequence to each chain, mapping
 * residues to sequence positions (by numbering when it fits, otherwise by alignment), and the per-chain
 * layout the sequence panel draws: residues, numbering gaps (with the missing sequence) and mismatches. */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});

const ONE = { ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G', HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', MSE: 'M', PHE: 'F', PRO: 'P', SER: 'S', THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V', SEC: 'U', PYL: 'O',
  SEP: 'S', TPO: 'T', PTR: 'Y', CSO: 'C', KCX: 'K', LLP: 'K', HYP: 'P', MLY: 'K', CME: 'C', CSD: 'C', CSS: 'C', PCA: 'E',
  DA: 'A', DC: 'C', DG: 'G', DT: 'T', DU: 'U', A: 'A', C: 'C', G: 'G', U: 'U' };
const NUC = new Set(['DA', 'DC', 'DG', 'DT', 'DU', 'A', 'C', 'G', 'U']);

/* FASTA (or bare sequence) → [{id, title, chains: [ids from an RCSB header, may be empty], seq}] */
function parseFasta(text) {
  const out = []; let cur = null;
  for (const raw of String(text).split(/\r?\n/)) {
    const line = raw.trim(); if (!line) continue;
    if (line[0] === '>') {
      const title = line.slice(1).trim();
      const m = /Chains?\s+([^|]+)/i.exec(title);
      const chains = m ? m[1].split(',').map((s) => s.trim().replace(/\[auth\s+([^\]]+)\]/i, '$1').split(/\s+/).pop()).filter(Boolean) : [];
      cur = { id: title.split(/[\s|]/)[0], title, chains, seq: '' }; out.push(cur);
    } else {
      if (!cur) { cur = { id: 'seq' + (out.length + 1), title: '', chains: [], seq: '' }; out.push(cur); }
      cur.seq += line.toUpperCase().replace(/[^A-Z]/g, '');
    }
  }
  return out.filter((s) => s.seq.length >= 2);
}
/* _entity_poly of an mmCIF model (deposited files carry the full construct sequence) */
function sequencesFromMmcif(text) {
  if (!/_entity_poly\./.test(text) || !RF.parseCifBlocks) return [];
  const out = [];
  for (const b of RF.parseCifBlocks(text)) for (const r of RF.cifCategory(b, '_entity_poly')) {
    const s = (r.pdbx_seq_one_letter_code_can || r.pdbx_seq_one_letter_code || '').replace(/\([A-Z0-9]+\)/g, 'X').replace(/[^A-Za-z]/g, '').toUpperCase();
    if (s.length < 2) continue;
    const chains = String(r.pdbx_strand_id || '').split(',').map((c) => c.trim()).filter(Boolean);
    out.push({ id: 'entity ' + r.entity_id, title: 'entity ' + r.entity_id + ' of the model', chains, seq: s });
  }
  return out;
}

/* polymer residues of each chain, in model order: [{chain, items: [{k, resSeq, iCode, one, resName}]}] (k = index into residues) */
function polymerChains(residues) {
  const by = new Map();
  residues.forEach((r, k) => {
    if (!(RF.AA.has(r.resName) || NUC.has(r.resName) || (ONE[r.resName] && r.atoms.length > 3))) return;
    if (!by.has(r.chain)) by.set(r.chain, []);
    by.get(r.chain).push({ k, resSeq: r.resSeq, iCode: r.iCode || ' ', one: ONE[r.resName] || 'X', resName: r.resName });
  });
  return Array.from(by, ([chain, items]) => ({ chain, items }));
}

/* mapping of one chain onto one sequence. First by numbering (seq index = resSeq + offset), the offset that
 * matches most residues; if that explains under 80% of them, by global alignment (Needleman–Wunsch,
 * free end gaps in the sequence). Returns {pos: Int32Array per item (−1 = unmapped), identity, method, offset} */
function mapChain(items, seq) {
  const n = items.length;
  if (!n) return { pos: new Int32Array(0), identity: 0, method: 'none' };
  let best = null;
  const lo = -items[n - 1].resSeq, hi = seq.length - items[0].resSeq;
  const plain = items.every((it) => it.iCode === ' ');
  if (plain) for (let o = lo; o <= hi; o++) {
    let m = 0, inside = 0;
    for (const it of items) { const p = it.resSeq + o; if (p >= 0 && p < seq.length) { inside++; if (seq[p] === it.one) m++; } }
    if (!best || m > best.m || (m === best.m && inside > best.inside)) best = { o, m, inside };
  }
  if (best && best.m >= 0.8 * n) {
    const pos = Int32Array.from(items, (it) => { const p = it.resSeq + best.o; return p >= 0 && p < seq.length ? p : -1; });
    return { pos, identity: best.m / n, method: 'numbering', offset: best.o };
  }
  // global alignment of the model's residues onto the sequence (free end gaps on the sequence side)
  const a = items.map((it) => it.one), b = seq, G = -3, M = 4, X = -1;
  const W = b.length + 1;
  const S = new Float64Array((n + 1) * W), T = new Uint8Array((n + 1) * W);
  for (let i = 1; i <= n; i++) { S[i * W] = G * i; T[i * W] = 1; }
  for (let j = 1; j <= b.length; j++) { S[j] = 0; T[j] = 2; }
  for (let i = 1; i <= n; i++) for (let j = 1; j <= b.length; j++) {
    const d = S[(i - 1) * W + j - 1] + (a[i - 1] === b[j - 1] ? M : X), u = S[(i - 1) * W + j] + G, l = S[i * W + j - 1] + (i === n ? 0 : G);
    if (d >= u && d >= l) { S[i * W + j] = d; T[i * W + j] = 0; } else if (u >= l) { S[i * W + j] = u; T[i * W + j] = 1; } else { S[i * W + j] = l; T[i * W + j] = 2; }
  }
  const pos = new Int32Array(n).fill(-1);
  let i = n, j = b.length, m = 0;
  while (i > 0 && j >= 0) {
    const t = j === 0 ? 1 : T[i * W + j];
    if (t === 0) { pos[i - 1] = j - 1; if (a[i - 1] === b[j - 1]) m++; i--; j--; } else if (t === 1) i--; else j--;
  }
  return { pos, identity: m / n, method: 'alignment' };
}

/* choose a sequence for every chain: the one its RCSB header names, else the best identity (≥ 30%) */
function assignSequences(residues, seqs) {
  const chains = polymerChains(residues), out = new Map();
  for (const c of chains) {
    let pick = null;
    const named = seqs.filter((s) => s.chains.includes(c.chain));
    for (const s of named.length ? named : seqs) {
      const m = mapChain(c.items, s.seq);
      if (!pick || m.identity > pick.map.identity) pick = { seq: s, map: m };
    }
    if (pick && (named.length || pick.map.identity >= 0.3)) out.set(c.chain, pick);
  }
  return { chains, byChain: out };
}

/* what the sequence panel draws for one chain: residues, gaps (by numbering; with the missing sequence when known),
 * mismatches and the unmodelled termini */
function chainLayout(chain, assigned) {
  const it = chain.items, seq = assigned ? assigned.seq.seq : null, pos = assigned ? assigned.map.pos : null;
  const out = [];
  if (seq && pos && pos[0] > 0) out.push({ type: 'gap', terminus: 'N', from: null, to: it[0].resSeq - 1, count: pos[0], missing: seq.slice(0, pos[0]) });
  for (let q = 0; q < it.length; q++) {
    const r = it[q];
    if (q > 0) {
      const prev = it[q - 1];
      const jump = r.iCode === ' ' && prev.iCode === ' ' ? r.resSeq - prev.resSeq - 1 : 0;
      let missing = '';
      if (seq && pos && pos[q - 1] >= 0 && pos[q] >= 0 && pos[q] - pos[q - 1] > 1) missing = seq.slice(pos[q - 1] + 1, pos[q]);
      const count = Math.max(jump, missing.length);
      if (count > 0) out.push({ type: 'gap', from: prev.resSeq + 1, to: r.resSeq - 1, count, missing });
      else if (jump < 0) out.push({ type: 'gap', from: prev.resSeq, to: r.resSeq, count: 0, missing: '', backwards: true });
    }
    const expected = seq && pos && pos[q] >= 0 ? seq[pos[q]] : null;
    out.push({ type: 'res', k: r.k, resSeq: r.resSeq, iCode: r.iCode, one: r.one, resName: r.resName, expected, mismatch: !!(expected && expected !== 'X' && r.one !== 'X' && expected !== r.one) });
  }
  const lastPos = pos ? pos[it.length - 1] : -1;
  if (seq && lastPos >= 0 && lastPos < seq.length - 1) out.push({ type: 'gap', terminus: 'C', from: it[it.length - 1].resSeq + 1, to: null, count: seq.length - 1 - lastPos, missing: seq.slice(lastPos + 1) });
  return out;
}

const THREE = {}; for (const [k, v] of Object.entries(ONE)) if (!THREE[v] && k.length === 3 && !['MSE', 'SEC', 'PYL', 'SEP', 'TPO', 'PTR', 'CSO', 'KCX', 'LLP', 'HYP', 'MLY', 'CME', 'CSD', 'CSS', 'PCA'].includes(k)) THREE[v] = k;
RF.SEQ = { ONE, THREE, parseFasta, sequencesFromMmcif, polymerChains, mapChain, assignSequences, chainLayout };
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — non-crystallographic symmetry (torsion-angle NCS restraints, B similarity) and TLS
 * (translation-libration-screw ADP groups with an isotropic residual per atom). */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});
const MR = root.MR;
const D2R = Math.PI / 180;

// ------------------------------------------------------------------ NCS
// chi definitions (atom names); period 2 where the terminal atoms are equivalent by symmetry
const CHI = {
  SER: [['N', 'CA', 'CB', 'OG']], CYS: [['N', 'CA', 'CB', 'SG']], THR: [['N', 'CA', 'CB', 'OG1']], VAL: [['N', 'CA', 'CB', 'CG1']],
  ILE: [['N', 'CA', 'CB', 'CG1'], ['CA', 'CB', 'CG1', 'CD1']], LEU: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'CD1']],
  MET: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'SD'], ['CB', 'CG', 'SD', 'CE']], MSE: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'SE'], ['CB', 'CG', 'SE', 'CE']],
  PHE: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'CD1', 2]], TYR: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'CD1', 2]],
  TRP: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'CD1']], HIS: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'ND1']],
  ASP: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'OD1', 2]], ASN: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'OD1']],
  GLU: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'CD'], ['CB', 'CG', 'CD', 'OE1', 2]], GLN: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'CD'], ['CB', 'CG', 'CD', 'OE1']],
  LYS: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'CD'], ['CB', 'CG', 'CD', 'CE'], ['CG', 'CD', 'CE', 'NZ']],
  ARG: [['N', 'CA', 'CB', 'CG'], ['CA', 'CB', 'CG', 'CD'], ['CB', 'CG', 'CD', 'NE'], ['CG', 'CD', 'NE', 'CZ']],
  PRO: [['N', 'CA', 'CB', 'CG']],
};
function dihedral(x, a, b, c, d) {
  const F = [x[3 * a] - x[3 * b], x[3 * a + 1] - x[3 * b + 1], x[3 * a + 2] - x[3 * b + 2]];
  const G = [x[3 * b] - x[3 * c], x[3 * b + 1] - x[3 * c + 1], x[3 * b + 2] - x[3 * c + 2]];
  const H = [x[3 * d] - x[3 * c], x[3 * d + 1] - x[3 * c + 1], x[3 * d + 2] - x[3 * c + 2]];
  const A = [F[1] * G[2] - F[2] * G[1], F[2] * G[0] - F[0] * G[2], F[0] * G[1] - F[1] * G[0]];
  const B = [H[1] * G[2] - H[2] * G[1], H[2] * G[0] - H[0] * G[2], H[0] * G[1] - H[1] * G[0]];
  const gl = Math.hypot(...G) || 1e-9;
  const cr = [B[1] * A[2] - B[2] * A[1], B[2] * A[0] - B[0] * A[2], B[0] * A[1] - B[1] * A[0]];
  const y = (cr[0] * G[0] + cr[1] * G[1] + cr[2] * G[2]) / gl, xx = A[0] * B[0] + A[1] * B[1] + A[2] * B[2];
  return { phi: Math.atan2(y, xx), F, G, H, A, B, gl };
}
// gradient of φ (Blondel & Karplus 1996) added with factor f
function addDihedralGrad(g, a, b, c, d, t, f) {
  const { F, G, H, A, B, gl } = t;
  const a2 = A[0] * A[0] + A[1] * A[1] + A[2] * A[2] || 1e-12, b2 = B[0] * B[0] + B[1] * B[1] + B[2] * B[2] || 1e-12;
  const fg = F[0] * G[0] + F[1] * G[1] + F[2] * G[2], hg = H[0] * G[0] + H[1] * G[1] + H[2] * G[2];
  for (let k = 0; k < 3; k++) {
    const dA = -gl / a2 * A[k], dD = gl / b2 * B[k];
    const dB = gl / a2 * A[k] + fg / (a2 * gl) * A[k] - hg / (b2 * gl) * B[k];
    const dC = -gl / b2 * B[k] - fg / (a2 * gl) * A[k] + hg / (b2 * gl) * B[k];
    g[3 * a + k] += f * dA; g[3 * b + k] += f * dB; g[3 * c + k] += f * dC; g[3 * d + k] += f * dD;
  }
}
const wrapP = (v, per) => { const p = 2 * Math.PI / per; let r = v % p; if (r > p / 2) r -= p; if (r < -p / 2) r += p; return r; };

/* Copies: polymer chains with the same residue numbering and ≥ 90 % identical residue names over ≥ 70 % of the
 * shorter chain. Returns {groups: [{chains, nMatched}], tors: [{ids:[[a,b,c,d] per copy], per}], atomPairs: [[i,j]]} */
function detectNCS(store, top, opts = {}) {
  const chains = new Map();
  for (const r of top.residues) {
    if (!RF.AA.has(r.resName) && !RF.NUC.has(r.resName)) continue;
    if (!chains.has(r.chain)) chains.set(r.chain, new Map());
    const m = new Map(); for (const i of r.atoms) { const a = store.atoms[i]; if ((a.altLoc === ' ' || a.altLoc === 'A') && !m.has(a.name)) m.set(a.name, i); }
    chains.get(r.chain).set(r.resSeq + (r.iCode || ' ').trim(), { name: r.resName, m });
  }
  const ids = Array.from(chains.keys()).filter((c) => chains.get(c).size >= 10);
  const used = new Set(), groups = [];
  for (let p = 0; p < ids.length; p++) {
    if (used.has(ids[p])) continue;
    const g = [ids[p]];
    for (let q = p + 1; q < ids.length; q++) {
      if (used.has(ids[q])) continue;
      const A = chains.get(ids[p]), B = chains.get(ids[q]);
      let same = 0, both = 0;
      for (const [k, r] of A) { const s = B.get(k); if (!s) continue; both++; if (s.name === r.name) same++; }
      if (both >= 0.7 * Math.min(A.size, B.size) && same >= 0.9 * both) { g.push(ids[q]); used.add(ids[q]); }
    }
    if (g.length > 1) { groups.push(g); used.add(ids[p]); }
  }
  const tors = [], atomPairs = [];
  for (const g of groups) {
    const ref = chains.get(g[0]);
    const keys = Array.from(ref.keys()).filter((k) => g.every((c) => chains.get(c).has(k) && chains.get(c).get(k).name === ref.get(k).name));
    // sequential neighbours for phi/psi
    const ordered = keys.slice();
    const at = (c, k, nm) => { const r = chains.get(c).get(k); return r ? r.m.get(nm) : undefined; };
    for (let t = 0; t < ordered.length; t++) {
      const k = ordered[t], kp = ordered[t - 1], kn = ordered[t + 1], rn = ref.get(k).name;
      const defs = [];
      if (kp !== undefined) defs.push([[kp, 'C'], [k, 'N'], [k, 'CA'], [k, 'C'], 1]);
      if (kn !== undefined) defs.push([[k, 'N'], [k, 'CA'], [k, 'C'], [kn, 'N'], 1]);
      for (const ch of CHI[rn] || []) defs.push([[k, ch[0]], [k, ch[1]], [k, ch[2]], [k, ch[3]], ch[4] || 1]);
      for (const d of defs) {
        const per = d[4];
        const q = g.map((c) => d.slice(0, 4).map(([kk, nm]) => at(c, kk, nm)));
        if (q.every((v) => v.every((i) => i !== undefined))) {
          // peptide link must exist (no gaps)
          if (d[0][1] === 'C' || d[3][1] === 'N') {
            const okLink = q.every((v) => { const a = d[0][1] === 'C' ? v[0] : v[2], b = d[0][1] === 'C' ? v[1] : v[3]; const x = store.xyz; return Math.hypot(x[3 * a] - x[3 * b], x[3 * a + 1] - x[3 * b + 1], x[3 * a + 2] - x[3 * b + 2]) < 2.0; });
            if (!okLink) continue;
          }
          tors.push({ ids: q, per });
        }
      }
      // atom pairs for B similarity (every atom present in all copies)
      for (const nm of ref.get(k).m.keys()) {
        const q = g.map((c) => at(c, k, nm));
        if (q.every((i) => i !== undefined)) atomPairs.push(q);
      }
    }
  }
  return { groups, tors, atomPairs };
}
/* Exclude torsions that genuinely differ between copies (|Δ| > cut against the circular mean). */
function ncsActive(ncs, x, cut = 40 * D2R) {
  let nOn = 0, nOff = 0;
  for (const t of ncs.tors) {
    const ph = t.ids.map((q) => dihedral(x, q[0], q[1], q[2], q[3]).phi * t.per);
    const m = Math.atan2(ph.reduce((s, v) => s + Math.sin(v), 0), ph.reduce((s, v) => s + Math.cos(v), 0));
    t.on = ph.every((v) => Math.abs(wrapP(v - m, 1)) / t.per <= cut);
    if (t.on) nOn++; else nOff++;
  }
  return { nOn, nOff };
}
/* E = w Σ_pairs Δφ² (Δ wrapped with the torsion's period); sigma in degrees */
function ncsTarget(ncs, x, g, sigma = 12, stats) {
  if (!ncs || !ncs.tors.length) return 0;
  const w = 1 / (sigma * D2R) ** 2;
  let E = 0, n = 0, s2 = 0;
  for (const t of ncs.tors) {
    if (t.on === false) continue;
    const tt = t.ids.map((q) => dihedral(x, q[0], q[1], q[2], q[3]));
    for (let a = 0; a < tt.length; a++) for (let b = a + 1; b < tt.length; b++) {
      const d = wrapP(tt[a].phi - tt[b].phi, t.per);
      E += w * d * d; n++; s2 += d * d;
      if (g) { const qa = t.ids[a], qb = t.ids[b]; addDihedralGrad(g, qa[0], qa[1], qa[2], qa[3], tt[a], 2 * w * d); addDihedralGrad(g, qb[0], qb[1], qb[2], qb[3], tt[b], -2 * w * d); }
    }
  }
  if (stats) stats.ncs = { n, rms: n ? Math.sqrt(s2 / n) / D2R : 0 };
  return E;
}
/* B similarity between copies: E = w Σ (Uiso_a − Uiso_b)², σ_B in Å²; gradient on the three diagonal U terms */
function ncsAdpTarget(ncs, U, gU, sigmaB = 6) {
  if (!ncs || !ncs.atomPairs.length) return 0;
  const su = sigmaB / (8 * Math.PI * Math.PI), w = 1 / (su * su);
  const ui = (i) => (U[6 * i] + U[6 * i + 1] + U[6 * i + 2]) / 3;
  let E = 0;
  for (const q of ncs.atomPairs) for (let a = 0; a < q.length; a++) for (let b = a + 1; b < q.length; b++) {
    const d = ui(q[a]) - ui(q[b]); E += w * d * d;
    if (gU) { const f = 2 * w * d / 3; for (let k = 0; k < 3; k++) { gU[6 * q[a] + k] += f; gU[6 * q[b] + k] -= f; } }
  }
  return E;
}

// ------------------------------------------------------------------ TLS
// parameters per group (20): T11 T22 T33 T12 T13 T23 (Å²), L same order (×1e-3 rad²), S11 S12 S13 S21 S22 S23 S31 S32 (×1e-2 Å·rad; S33 = −S11−S22)
const LS = 1e-3, SS = 1e-2;
function tlsU(r, th, out) {
  const T = [[th[0], th[3], th[4]], [th[3], th[1], th[5]], [th[4], th[5], th[2]]];
  const L = [[th[6], th[9], th[10]], [th[9], th[7], th[11]], [th[10], th[11], th[8]]].map((row) => row.map((v) => v * LS));
  const S = [[th[12], th[13], th[14]], [th[15], th[16], th[17]], [th[18], th[19], -th[12] - th[16]]].map((row) => row.map((v) => v * SS));
  const [x, y, z] = r;
  const A = [[0, z, -y], [-z, 0, x], [y, -x, 0]];
  const U = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) {
    let v = T[i][j];
    for (let k = 0; k < 3; k++) for (let l = 0; l < 3; l++) v += A[i][k] * L[k][l] * A[j][l];
    for (let k = 0; k < 3; k++) v += A[i][k] * S[k][j] + S[k][i] * A[j][k];
    U[i][j] = v;
  }
  out[0] = U[0][0]; out[1] = U[1][1]; out[2] = U[2][2]; out[3] = U[0][1]; out[4] = U[0][2]; out[5] = U[1][2];
  return out;
}
/* Groups: one per polymer chain (with its ligands of the same chain), ≥ 30 atoms; waters excluded. */
function tlsGroups(store, prev) {
  const by = new Map();
  for (let i = 0; i < store.n; i++) {
    const a = store.atoms[i];
    if (RF.WATERS.has(a.resName)) continue;
    if (!by.has(a.chain)) by.set(a.chain, []);
    by.get(a.chain).push(i);
  }
  const groups = [], of = new Int32Array(store.n).fill(-1);
  for (const [chain, atoms] of by) {
    const nPoly = atoms.filter((i) => RF.AA.has(store.atoms[i].resName) || RF.NUC.has(store.atoms[i].resName)).length;
    if (nPoly < 30) continue;
    const o = [0, 0, 0]; for (const i of atoms) for (let k = 0; k < 3; k++) o[k] += store.xyz[3 * i + k] / atoms.length;
    const old = prev && prev.find((g) => g.chain === chain);
    const th = old ? Float64Array.from(old.theta) : new Float64Array(20);
    const origin = old ? old.origin : o;
    // basis: U_i = Σ_k θ_k B_ik (linear in θ)
    const basis = new Float64Array(atoms.length * 120), e = new Float64Array(20), u = new Float64Array(6);
    atoms.forEach((i, m) => {
      const r = [store.xyz[3 * i] - origin[0], store.xyz[3 * i + 1] - origin[1], store.xyz[3 * i + 2] - origin[2]];
      for (let k = 0; k < 20; k++) { e.fill(0); e[k] = 1; tlsU(r, e, u); for (let q = 0; q < 6; q++) basis[m * 120 + k * 6 + q] = u[q]; }
    });
    groups.push({ chain, atoms: Int32Array.from(atoms), origin, theta: th, basis });
    for (const i of atoms) of[i] = groups.length - 1;
  }
  return { groups, of };
}
function tlsAtomU(gr, m, out) {
  out.fill(0);
  for (let k = 0; k < 20; k++) { const t = gr.theta[k]; if (!t) continue; for (let q = 0; q < 6; q++) out[q] += t * gr.basis[m * 120 + k * 6 + q]; }
  return out;
}
function tlsRemarks(tls) {
  const L = [];
  if (!tls || !tls.groups.length) return L;
  const f = (v, d = 4) => (v >= 0 ? ' ' : '') + v.toFixed(d);
  L.push('TLS DETAILS');
  L.push(`  NUMBER OF TLS GROUPS  : ${tls.groups.length}`);
  tls.groups.forEach((g, k) => {
    const t = g.theta, D = 1 / (D2R * D2R), S = SS / D2R;
    L.push(`  TLS GROUP : ${k + 1}`);
    L.push(`   SELECTION: CHAIN ${g.chain}`);
    L.push(`   ORIGIN FOR THE GROUP (A): ${g.origin.map((v) => v.toFixed(4)).join(' ')}`);
    L.push(`   T TENSOR`); L.push(`     T11: ${f(t[0])} T22: ${f(t[1])}`); L.push(`     T33: ${f(t[2])} T12: ${f(t[3])}`); L.push(`     T13: ${f(t[4])} T23: ${f(t[5])}`);
    L.push(`   L TENSOR`); L.push(`     L11: ${f(t[6] * LS * D)} L22: ${f(t[7] * LS * D)}`); L.push(`     L33: ${f(t[8] * LS * D)} L12: ${f(t[9] * LS * D)}`); L.push(`     L13: ${f(t[10] * LS * D)} L23: ${f(t[11] * LS * D)}`);
    L.push(`   S TENSOR`);
    L.push(`     S11: ${f(t[12] * S)} S12: ${f(t[13] * S)} S13: ${f(t[14] * S)}`);
    L.push(`     S21: ${f(t[15] * S)} S22: ${f(t[16] * S)} S23: ${f(t[17] * S)}`);
    L.push(`     S31: ${f(t[18] * S)} S32: ${f(t[19] * S)} S33: ${f((-t[12] - t[16]) * S)}`);
  });
  return L;
}

RF.NCS_CHI = CHI;
RF.detectNCS = detectNCS;
RF.ncsActive = ncsActive;
RF.ncsTarget = ncsTarget;
RF.ncsAdpTarget = ncsAdpTarget;
RF.dihedralGrad = { dihedral, addDihedralGrad };
RF.tlsU = tlsU;
RF.tlsGroups = tlsGroups;
RF.tlsAtomU = tlsAtomU;
RF.tlsRemarks = tlsRemarks;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Refine — refinement protocol: macrocycles of bulk-solvent/scale update, coordinate minimisation
 * (ML X-ray target + geometry restraints) and ADP minimisation (isotropic, anisotropic or mixed), with
 * automatic weights and a cross-validated decision on anisotropic ADPs. */
(function (root) {
'use strict';
const RF = root.RF || (root.RF = {});
const MR = root.MR;
const E8 = 8 * Math.PI * Math.PI;
const VERSION = '0.2.8.1'; // bump on every change
RF.VERSION = VERSION;
// licence marking carried by every output (PDB, mmCIF, MTZ, report, zip)
RF.LICENCE = { name: 'GNU AGPL-3.0', email: 'licences@echolifesciences.com', text: 'Open-source software under the GNU Affero General Public License v3.0; source code at https://github.com/asgodoy/sextant' };

function targetBondRmsd(d) { return d <= 1.0 ? 0.016 : d <= 1.5 ? 0.013 : d <= 2.5 ? 0.010 : d <= 3.5 ? 0.008 : 0.006; }
function gapLimit(d) { return 0.025 + 0.015 * Math.min(4, d); }
const tick = () => new Promise((r) => setTimeout(r, 0));

function mean(a) { return a.length ? a.reduce((x, y) => x + y, 0) / a.length : NaN; }
function logModel(log, store, top, userLib) {
  const chains = new Map(), ligs = new Map(); let nProt = 0, nNuc = 0, nW = 0, nAlt = 0, nAni = 0;
  for (const r of top.residues) {
    if (RF.WATERS.has(r.resName)) { nW++; continue; }
    if (RF.AA.has(r.resName)) { nProt++; chains.set(r.chain, (chains.get(r.chain) || 0) + 1); continue; }
    if (RF.NUC.has(r.resName)) { nNuc++; chains.set(r.chain, (chains.get(r.chain) || 0) + 1); continue; }
    ligs.set(r.resName, (ligs.get(r.resName) || 0) + 1);
  }
  for (let i = 0; i < store.n; i++) { if (store.atoms[i].altLoc && store.atoms[i].altLoc !== ' ') nAlt++; nAni += store.aniso[i]; }
  log(`  Polymer: ${nProt} amino acids${nNuc ? ', ' + nNuc + ' nucleotides' : ''} in ${chains.size} chain${chains.size === 1 ? '' : 's'} (${Array.from(chains).map(([c, k]) => c + ': ' + k).join(', ')}); ${nW} waters${ligs.size ? '; other residues: ' + Array.from(ligs).map(([c, k]) => c + (k > 1 ? ' ×' + k : '')).join(', ') : ''}.`);
  if (nAlt || nAni) log(`  Input: ${nAlt} atoms in alternate conformations, ${nAni} atoms with ANISOU records.`);
  const R = top.report;
  const src = [];
  const user = Array.from(ligs.keys()).filter((c) => userLib && userLib[c]), built = Array.from(ligs.keys()).filter((c) => !(userLib && userLib[c]) && RF.LIB && RF.LIB[c]);
  if (built.length) src.push('built-in library for ' + built.join(', '));
  if (user.length) src.push('your CIF for ' + user.join(', '));
  if (R.noDict.size) src.push('input geometry for ' + Array.from(R.noDict.keys()).join(', '));
  if (src.length) log(`  Ligand restraints: ${src.join('; ')}.`);
}
function median(a) { if (!a.length) return NaN; const s = a.slice().sort((x, y) => x - y); return s[Math.floor(s.length / 2)]; }

// ------------------------------------------------------------------ map at atom positions (for ADP selection and RSCC-like checks)
function mapAtAtoms(data, coeffs, store) {
  const n = data.n;
  const h = new Int32Array(n), k = new Int32Array(n), l = new Int32Array(n), F = new Float32Array(n), P = new Float32Array(n);
  for (let r = 0; r < n; r++) { h[r] = data.hkl[3 * r]; k[r] = data.hkl[3 * r + 1]; l[r] = data.hkl[3 * r + 2]; F[r] = coeffs.FWT[r]; P[r] = coeffs.PHWT[r]; }
  const syn = root.DVFFT.synthesize({ h, k, l, F, phi: P, cell: data.cell.params, symops: data.ops, dmin: data.dmin, rate: 2.5, maxPoints: 8e6 });
  const { data: rho, N } = syn;
  // DVFFT.synthesize gives Σ F e^{iφ} e^{-2πi h·x}; density convention ρ(x) = Σ F e^{iφ} e^{-2πi h·x} — matches.
  let s = 0, s2 = 0; for (let i = 0; i < rho.length; i++) { s += rho[i]; s2 += rho[i] * rho[i]; }
  const mean = s / rho.length, sd = Math.sqrt(Math.max(1e-30, s2 / rho.length - mean * mean));
  const frac = RF.packAtoms(store, data.cell);
  const out = new Float64Array(store.n);
  for (let i = 0; i < store.n; i++) {
    const f = [0, 1, 2].map((a) => { const v = frac[3 * i + a] * N[a]; return v - Math.floor(v / N[a]) * N[a]; });
    const i0 = f.map(Math.floor), d = f.map((v, a) => v - i0[a]);
    let val = 0;
    for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) for (let c = 0; c < 2; c++) {
      const w = (a ? d[0] : 1 - d[0]) * (b ? d[1] : 1 - d[1]) * (c ? d[2] : 1 - d[2]);
      const ix = (i0[0] + a) % N[0], iy = (i0[1] + b) % N[1], iz = (i0[2] + c) % N[2];
      val += w * rho[ix + N[0] * (iy + N[1] * iz)];
    }
    out[i] = (val - mean) / sd;
  }
  return out;
}

// ------------------------------------------------------------------ Ramachandran (same regions as the Echo Density Viewer)
function inR(v, a, b) { return v >= a && v <= b; }
function ramaClass(phi, psi, type) {
  if (type === 'gly') return Math.abs(phi) < 35 ? 'outlier' : 'allowed';
  if (type === 'pro') {
    if (!inR(phi, -105, -35)) return 'outlier';
    if (!(inR(psi, -75, 20) || psi >= 90 || psi <= -160)) return 'outlier';
    return inR(phi, -90, -50) ? 'core' : 'allowed';
  }
  if ((inR(phi, -120, -35) && inR(psi, -75, -5)) || (inR(phi, -170, -50) && psi >= 100)) return 'core';
  if (inR(phi, -180, -25) && inR(psi, -120, 60)) return 'allowed';
  if (inR(phi, -180, -40) && (psi >= 50 || psi <= -150)) return 'allowed';
  if (inR(phi, 35, 95) && inR(psi, -15, 90)) return 'allowed';
  return 'outlier';
}
function ramachandran(store, top) {
  const res = top.residues.filter((r) => RF.AA.has(r.resName));
  const nameIdx = (r) => { const m = new Map(); for (const i of r.atoms) { const a = store.atoms[i]; if (a.altLoc === ' ' || a.altLoc === 'A') if (!m.has(a.name)) m.set(a.name, i); } return m; };
  const maps = res.map(nameIdx);
  const out = { n: 0, core: 0, allowed: 0, outlier: 0, list: [] };
  const d = (i, j) => Math.hypot(store.xyz[3 * i] - store.xyz[3 * j], store.xyz[3 * i + 1] - store.xyz[3 * j + 1], store.xyz[3 * i + 2] - store.xyz[3 * j + 2]);
  for (let k = 1; k + 1 < res.length; k++) {
    const p = maps[k - 1], c = maps[k], nx = maps[k + 1];
    if (res[k - 1].chain !== res[k].chain || res[k + 1].chain !== res[k].chain) continue;
    if (!p.has('C') || !c.has('N') || !c.has('CA') || !c.has('C') || !nx.has('N')) continue;
    if (d(p.get('C'), c.get('N')) > 2.0 || d(c.get('C'), nx.get('N')) > 2.0) continue;
    const phi = RF.dihedralDeg(store, p.get('C'), c.get('N'), c.get('CA'), c.get('C'));
    const psi = RF.dihedralDeg(store, c.get('N'), c.get('CA'), c.get('C'), nx.get('N'));
    const type = res[k].resName === 'GLY' ? 'gly' : res[k].resName === 'PRO' ? 'pro' : 'general';
    const cls = ramaClass(phi, psi, type);
    out.n++; out[cls]++;
    (out.points || (out.points = [])).push([Math.round(phi * 10) / 10, Math.round(psi * 10) / 10, type === 'gly' ? 1 : type === 'pro' ? 2 : 0, cls === 'core' ? 0 : cls === 'allowed' ? 1 : 2]);
    if (cls === 'outlier') out.list.push(res[k].resName + ' ' + res[k].chain + res[k].resSeq);
    out.list.length = Math.min(out.list.length, 50);
  }
  return out;
}

// ------------------------------------------------------------------ main entry
/* inp: {mtz, modelText, modelName, userLib}
 * opts: {cycles, dmin, dmax, obs, freeLabel, adpMode ('auto'|'iso'|'mixed'|'aniso'), xyzIter, adpIter, backend ('gpu'|'cpu'), wxyz, wadp}
 * ui: {log(s), stage(name, frac), cycle(stats), shouldStop()} */
async function refine(inp, opts = {}, ui = {}) {
  const T0 = Date.now();
  const logLines = [];
  const log = (s) => { logLines.push(s); if (ui.log) ui.log(s); };
  const stage = async (s, f) => { if (ui.stage) await ui.stage(s, f); };
  const stop = () => (ui.shouldStop ? ui.shouldStop() : false);
  const el = () => `${((Date.now() - T0) / 1000).toFixed(1)} s`;
  const step = (t) => log(`— ${t}  [${el()}]`);
  log(`Sextant Refine ${VERSION} · ${new Date().toISOString().replace('T', ' ').slice(0, 19)} UTC`);
  log(`Settings: ${opts.cycles || 5} macrocycles; ADP model ${opts.adpMode || 'auto'}; ${opts.xyzIter || 25} coordinate and ${opts.adpIter || 25} B-factor iterations per cycle; X-ray weight ${typeof opts.wxyz === 'number' ? 'fixed at ' + opts.wxyz : 'automatic'}; waters ${opts.waters === false ? 'off' : 'on'}${opts.dmin ? '; high-resolution cut ' + opts.dmin + ' Å' : ''}${opts.dmax ? '; low-resolution cut ' + opts.dmax + ' Å' : ''}.`);

  // ---- data
  await stage('Reading data', 0.01);
  step('Step 1 · Diffraction data');
  const data = RF.prepareData(inp.mtz, { obs: opts.obs, dmin: opts.dmin, dmax: opts.dmax, freeLabel: opts.freeLabel, log: (m) => log('  ' + m) });
  {
    const rows = data.allRows, s2hi = 1 / (data.dmin * data.dmin) * (1 + 1e-9), s2lo = 1 / (data.dmax * data.dmax) * (1 - 1e-9);
    let outR = 0, unmeas = 0;
    for (const e of rows) { if (e.absent) continue; if (e.s2 > s2hi || e.s2 < s2lo) { outR++; continue; } if (!isFinite(e.obs)) unmeas++; }
    const nonpos = rows.length - data.nAbsent - outR - unmeas - data.n;
    log(`  MTZ: ${inp.mtz.nref} reflections, ${inp.mtz.ncol} columns; cell ${data.cell.params.map((v, i) => v.toFixed(i < 3 ? 2 : 1)).join(' ')}; space group ${data.spgName} (${data.ops.length} symmetry operators).`);
    log(`  Observations: ${data.choice.label}${data.choice.sigLabel ? '/' + data.choice.sigLabel : ''}${data.choice.intensity ? ' (intensities, converted with French & Wilson)' : ' (amplitudes)'}; R-free flags: ${data.freeGenerated ? 'generated (5%)' : data.freeLabel + ' = ' + data.freeVal}.`);
    log(`  Used ${data.n} reflections from ${data.dmax.toFixed(2)} to ${data.dmin.toFixed(2)} Å (${data.nWork} work, ${data.nFree} free = ${(100 * data.nFree / data.n).toFixed(1)}%). Left out: ${data.nAbsent} systematic absences, ${outR} outside the resolution range, ${unmeas} unmeasured${nonpos > 0 ? ', ' + nonpos + ' with F ≤ 0' : ''}.`);
    try {
      const ds = RF.dataStatistics(data, null);
      data.stats = ds;
      log(`  Completeness ${ds.completeness.toFixed(1)}% (${ds.outer.completeness.toFixed(1)}% in ${ds.outer.dlo.toFixed(2)}–${ds.outer.dhi.toFixed(2)} Å)${ds.ioversig != null ? `; ⟨I/σ(I)⟩ ${ds.ioversig.toFixed(1)} (${ds.outer.ioversig.toFixed(1)})` : ''}; ${ds.nExpected} unique reflections possible.`);
    } catch (e) { log('  Data statistics could not be computed: ' + e.message); }
  }
  if (data.nFree < 500) log(`  Warning: only ${data.nFree} test reflections; R-free and the ML parameters will be noisy.`);

  // ---- model
  step('Step 2 · Model and restraints');
  const parsed = RF.parseModel(inp.modelText);
  let store = RF.buildStore(parsed, { log: (m) => log('  ' + m) });
  if (store.n < 10) throw new Error('The model has fewer than 10 atoms.');
  if (parsed.cryst && parsed.cryst.cell && parsed.cryst.cell.every(isFinite)) {
    const dc = parsed.cryst.cell.map((v, i) => Math.abs(v - data.cell.params[i]) / data.cell.params[i]);
    if (Math.max(...dc) > 0.01) log(`  Warning: the model's CRYST1 cell (${parsed.cryst.cell.map((v) => v.toFixed(2)).join(' ')}) differs from the MTZ cell by more than 1%; the MTZ cell is used.`);
  }
  let top = RF.buildTopology(store, { log: (m) => log('  ' + m), userLib: inp.userLib });
  const elOf = (a) => (RF.IT92[a.element] ? a.element : 'C');
  let elements = [...new Set(store.atoms.map(elOf).concat(['O']))];
  let elIdx = Int32Array.from(store.atoms.map((a) => elements.indexOf(elOf(a))));
  const nWater = store.atoms.filter((a) => RF.WATERS.has(a.resName)).length;
  log(`  Model: ${store.n} atoms (${nWater} waters), ${top.residues.length} residues.`);
  // waters in the input model (placed by the user or validated in an earlier run) are only removed for clear errors
  const inputWaters = opts.keepInputWaters === false ? null : new Set(store.atoms.filter((a) => RF.WATERS.has(a.resName)).map((a) => a.chain + '|' + a.resSeq + '|' + (a.iCode || ' ')));
  // ---- NCS
  let ncs = null;
  function setupNCS(quiet) {
    ncs = (opts.ncs || 'auto') !== 'off' ? RF.detectNCS(store, top) : null;
    if (ncs && !ncs.groups.length) ncs = null;
    if (!ncs) { if (!quiet && (opts.ncs || 'auto') !== 'off') log('  NCS: no copies of the same chain found (chains with ≥ 90% identical residues over ≥ 70% of their length).'); return; }
    const a = RF.ncsActive(ncs, store.xyz);
    if (!quiet) log(`  NCS: ${ncs.groups.map((g) => g.join('/')).join(', ')} — ${ncs.tors.length} matched torsions (φ, ψ, χ), ${a.nOff} differ by more than 40° and are left free; torsion restraints σ 12°, B-factor similarity σ 6 Å² over ${ncs.atomPairs.length} atom sets.`);
  }
  setupNCS(false);
  logModel(log, store, top, inp.userLib);
  if (RF.WATERS && nWater && RF.dataStatistics) { /* nothing */ }
  try { const wb = RF.wilsonB(data, store); data.stats && (data.stats.wilsonB = wb); if (wb != null) log(`  Wilson B from the data and the model composition: ${wb.toFixed(1)} Å².`); } catch (e) { /* ignore */ }

  // ---- backend
  let backend = null;
  if (opts.backend !== 'cpu' && RF.makeGPU) {
    try { backend = await RF.makeGPU(data, elements, elIdx, opts.gpuDevice); } catch (e) { log('WebGPU unavailable (' + e.message + '); using the CPU.'); backend = null; }
  }
  if (!backend) backend = RF.makeCPU(data, elements, elIdx);
  log(`  Structure factors on: ${backend.name}${backend.adapterName ? ' (' + backend.adapterName + ')' : ''}.`);

  const cell = data.cell, Mt = MR.M3.T(cell.M);
  const dmin = data.dmin;
  const S = { Fc: null, Fm: null, sc: null, ab: null, Fmod: null, mask: null };
  let nb = null;

  async function computeFc() { return await backend.fcalc(RF.packAtoms(store, cell), store.U, store.occ, store.aniso); }
  async function updateAll(withMask) {
    if (withMask || !S.Fm) { S.mask = RF.solventMask(store, data, {}); S.Fm = RF.fmaskFromGrid(S.mask, data); }
    S.Fc = await computeFc();
    S.sc = RF.fitScales(data, S.Fc, S.Fm);
    S.Fmod = RF.fmodel(data, S.Fc, S.Fm, S.sc);
    S.ab = RF.estimateAlphaBeta(data, S.Fmod);
  }
  function geomStats() {
    const s = {};
    RF.geomTarget(top, store.xyz, null, s);
    if (nb) RF.nonbondedTarget(nb, store.xyz, null, s);
    if (ncs) RF.ncsTarget(ncs, store.xyz, null, 12, s);
    RF.adpTarget(top, store, store.U, null, {}, s);
    return s;
  }
  function bStats() {
    const prot = [], wat = [];
    let nA = 0;
    for (let i = 0; i < store.n; i++) { const b = RF.bIso(store.U, i); (RF.WATERS.has(store.atoms[i].resName) ? wat : prot).push(b); nA += store.aniso[i]; }
    const mean = (a) => (a.length ? a.reduce((x, y) => x + y, 0) / a.length : NaN);
    return { mean: mean(prot), water: mean(wat), min: Math.min(...prot), max: Math.max(...prot), nAniso: nA };
  }
  function snapshot() { return { xyz: Float64Array.from(store.xyz), U: Float64Array.from(store.U), aniso: Uint8Array.from(store.aniso) }; }
  function restore(s) { store.xyz.set(s.xyz); store.U.set(s.U); store.aniso.set(s.aniso); }

  // ---- X-ray target helpers
  async function xrayXYZ(x, g, wx) {
    store.xyz.set(x);
    const frac = RF.packAtoms(store, cell);
    const Fc = await backend.fcalc(frac, store.U, store.occ, store.aniso);
    S.lastFc = Fc;
    const Fmod = RF.fmodel(data, Fc, S.Fm, S.sc);
    const ml = RF.mlTarget(data, Fmod, S.sc, S.ab, !!g);
    if (g) {
      const gr = await backend.gradient(frac, store.U, store.occ, store.aniso, ml.G);
      for (let i = 0; i < store.n; i++) {
        const a = gr.gx[3 * i], b = gr.gx[3 * i + 1], c = gr.gx[3 * i + 2];
        g[3 * i] += wx * (Mt[0] * a + Mt[1] * b + Mt[2] * c);
        g[3 * i + 1] += wx * (Mt[3] * a + Mt[4] * b + Mt[5] * c);
        g[3 * i + 2] += wx * (Mt[6] * a + Mt[7] * b + Mt[8] * c);
      }
    }
    return wx * ml.L;
  }
  // ADP parameter vector (B units): iso atom → 1, aniso → 6
  function adpLayout() {
    const off = new Int32Array(store.n + 1);
    for (let i = 0; i < store.n; i++) off[i + 1] = off[i] + (store.aniso[i] && !isTLS(i) ? 6 : 1);
    return off;
  }
  function uToV(off) {
    const v = new Float64Array(off[store.n]);
    for (let i = 0; i < store.n; i++) {
      if (isTLS(i)) v[off[i]] = E8 * tls.resid[i];
      else if (store.aniso[i]) for (let q = 0; q < 6; q++) v[off[i] + q] = E8 * store.U[6 * i + q];
      else v[off[i]] = E8 * RF.uIso(store.U, i);
    }
    return v;
  }
  function vToU(v, off, U) {
    for (let i = 0; i < store.n; i++) {
      if (isTLS(i)) { const r = v[off[i]] / E8; tls.resid[i] = r; for (let q = 0; q < 6; q++) U[6 * i + q] = tls.ut[6 * i + q] + (q < 3 ? r : 0); }
      else if (store.aniso[i]) for (let q = 0; q < 6; q++) U[6 * i + q] = v[off[i] + q] / E8;
      else { const u = v[off[i]] / E8; U[6 * i] = U[6 * i + 1] = U[6 * i + 2] = u; U[6 * i + 3] = U[6 * i + 4] = U[6 * i + 5] = 0; }
    }
  }
  async function adpTargetFn(v, g, off, wa) {
    vToU(v, off, store.U);
    const frac = RF.packAtoms(store, cell);
    const Fc = await backend.fcalc(frac, store.U, store.occ, store.aniso);
    const Fmod = RF.fmodel(data, Fc, S.Fm, S.sc);
    const ml = RF.mlTarget(data, Fmod, S.sc, S.ab, !!g);
    const gradU = g ? new Float64Array(6 * store.n) : null;
    const Er = RF.adpTarget(top, store, store.U, gradU, {}) + RF.ncsAdpTarget(ncs, store.U, gradU);
    if (g) {
      const gr = await backend.gradient(frac, store.U, store.occ, store.aniso, ml.G);
      for (let i = 0; i < store.n; i++) {
        const o = off[i];
        if (isTLS(i)) g[o] += (wa * (gr.gU[6 * i] + gr.gU[6 * i + 1] + gr.gU[6 * i + 2]) + gradU[6 * i] + gradU[6 * i + 1] + gradU[6 * i + 2]) / E8;
        else if (store.aniso[i]) for (let q = 0; q < 6; q++) g[o + q] += (wa * gr.gU[6 * i + q] + gradU[6 * i + q]) / E8;
        else g[o] += (wa * gr.gU[6 * i] + gradU[6 * i] + gradU[6 * i + 1] + gradU[6 * i + 2]) / E8;
      }
    }
    return wa * ml.L + Er;
  }

  // ---- TLS: U_i = U_TLS(group) + residual isotropic u_i
  let tls = null;
  function isTLS(i) { return !!(tls && tls.of[i] >= 0); }
  function tlsApply() {
    const u = new Float64Array(6);
    for (const gr of tls.groups) gr.atoms.forEach((i, m) => {
      RF.tlsAtomU(gr, m, u);
      for (let q = 0; q < 6; q++) { tls.ut[6 * i + q] = u[q]; store.U[6 * i + q] = u[q] + (q < 3 ? tls.resid[i] : 0); }
    });
  }
  function setupTLS(prev) {
    const t = RF.tlsGroups(store, prev);
    tls = { groups: t.groups, of: t.of, resid: new Float64Array(store.n), ut: new Float64Array(6 * store.n) };
    const u = new Float64Array(6);
    for (const gr of tls.groups) gr.atoms.forEach((i, m) => {
      RF.tlsAtomU(gr, m, u);
      // residual = what the TLS part does not explain of the current isotropic B (kept ≥ 1 Å²)
      tls.resid[i] = Math.max(1 / E8, RF.uIso(store.U, i) - (u[0] + u[1] + u[2]) / 3);
      store.aniso[i] = 1;
    });
    tlsApply();
  }
  /* starting TLS from the input anisotropic tensors (e.g. a model refined elsewhere with TLS): least squares of
   * U_in ≈ U_TLS(θ) + u_res·I per group, alternating θ (20 linear parameters) and the per-atom isotropic residual */
  function tlsFromInput(Uin, anIn) {
    let nFit = 0;
    for (const gr of tls.groups) {
      const at = Array.from(gr.atoms), m = at.length;
      if (at.filter((i) => anIn[i]).length < 0.8 * m) continue;
      const res = new Float64Array(m), wq = [1, 1, 1, 2, 2, 2];
      for (let it = 0; it < 8; it++) {
        const A = new Float64Array(400), bv = new Float64Array(20);
        at.forEach((i, k) => { if (!anIn[i]) return; for (let q = 0; q < 6; q++) { const y = Uin[6 * i + q] - (q < 3 ? res[k] : 0); for (let a = 0; a < 20; a++) { const ba = gr.basis[k * 120 + a * 6 + q]; if (!ba) continue; bv[a] += wq[q] * ba * y; for (let c = 0; c < 20; c++) A[20 * a + c] += wq[q] * ba * gr.basis[k * 120 + c * 6 + q]; } } });
        for (let a = 0; a < 20; a++) A[21 * a] += 1e-9 + 1e-6 * A[21 * a];
        const th = solveSym(A, bv, 20); if (!th) break;
        gr.theta.set(th);
        const u = new Float64Array(6);
        at.forEach((i, k) => { RF.tlsAtomU(gr, k, u); const d = anIn[i] ? (Uin[6 * i] + Uin[6 * i + 1] + Uin[6 * i + 2] - u[0] - u[1] - u[2]) / 3 : RF.uIso(Uin, i) - (u[0] + u[1] + u[2]) / 3; res[k] = Math.max(1 / E8, d); });
      }
      // keep every total U positive definite with a margin (the residual is isotropic, so it lifts all eigenvalues)
      const u = new Float64Array(6);
      at.forEach((i, k) => { RF.tlsAtomU(gr, k, u); const ev = RF.eigSym3([u[0], u[3], u[4], u[3], u[1], u[5], u[4], u[5], u[2]]).values; tls.resid[i] = Math.max(res[k], 0.004 - Math.min(...ev), 1 / E8); });
      nFit++;
    }
    tlsApply(); RF.fixAdp(store.U, store.aniso, store.n);
    return nFit;
  }
  function solveSym(A, b, n) { // Gaussian elimination with partial pivoting
    const M = Float64Array.from(A), x = Float64Array.from(b);
    for (let c = 0; c < n; c++) {
      let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r * n + c]) > Math.abs(M[p * n + c])) p = r;
      if (Math.abs(M[p * n + c]) < 1e-30) return null;
      if (p !== c) { for (let k = 0; k < n; k++) { const t = M[c * n + k]; M[c * n + k] = M[p * n + k]; M[p * n + k] = t; } const t = x[c]; x[c] = x[p]; x[p] = t; }
      for (let r = c + 1; r < n; r++) { const f = M[r * n + c] / M[c * n + c]; if (!f) continue; for (let k = c; k < n; k++) M[r * n + k] -= f * M[c * n + k]; x[r] -= f * x[c]; }
    }
    for (let c = n - 1; c >= 0; c--) { let s0 = x[c]; for (let k = c + 1; k < n; k++) s0 -= M[c * n + k] * x[k]; x[c] = s0 / M[c * n + c]; }
    return x;
  }
  async function tlsStep(wa, iters) {
    const G = tls.groups, v = new Float64Array(20 * G.length);
    G.forEach((g, k) => v.set(g.theta, 20 * k));
    const f = async (x, g) => {
      G.forEach((gr, k) => gr.theta.set(x.subarray(20 * k, 20 * k + 20)));
      tlsApply();
      const frac = RF.packAtoms(store, cell);
      const Fc = await backend.fcalc(frac, store.U, store.occ, store.aniso);
      const ml = RF.mlTarget(data, RF.fmodel(data, Fc, S.Fm, S.sc), S.sc, S.ab, !!g);
      const gradU = g ? new Float64Array(6 * store.n) : null;
      let E = wa * ml.L + RF.adpTarget(top, store, store.U, gradU, {}) + RF.ncsAdpTarget(ncs, store.U, gradU);
      // keep every atom's total U positive definite
      for (const gr of G) for (const i of gr.atoms) {
        const U = store.U, eg = RF.eigSym3([U[6 * i], U[6 * i + 3], U[6 * i + 4], U[6 * i + 3], U[6 * i + 1], U[6 * i + 5], U[6 * i + 4], U[6 * i + 5], U[6 * i + 2]]);
        const ev = eg.values, k = ev.indexOf(Math.min(...ev)), mn = ev[k];
        if (mn < 0.002) {
          E += 1e5 * (0.002 - mn) ** 2;
          if (gradU && eg.vectors) { // d(min eigenvalue)/dU = v vᵀ (off-diagonal terms appear twice)
            const v = eg.vectors[k], f = -2e5 * (0.002 - mn);
            gradU[6 * i] += f * v[0] * v[0]; gradU[6 * i + 1] += f * v[1] * v[1]; gradU[6 * i + 2] += f * v[2] * v[2];
            gradU[6 * i + 3] += 2 * f * v[0] * v[1]; gradU[6 * i + 4] += 2 * f * v[0] * v[2]; gradU[6 * i + 5] += 2 * f * v[1] * v[2];
          }
        }
      }
      if (g) {
        const gr = await backend.gradient(frac, store.U, store.occ, store.aniso, ml.G);
        G.forEach((grp, k) => grp.atoms.forEach((i, m) => {
          for (let q = 0; q < 6; q++) {
            const dU = wa * gr.gU[6 * i + q] + gradU[6 * i + q];
            if (!dU) continue;
            for (let kk = 0; kk < 20; kk++) g[20 * k + kk] += grp.basis[m * 120 + kk * 6 + q] * dU;
          }
        }));
      }
      return E;
    };
    const res = await RF.lbfgs(f, v, { maxIter: iters, maxShift: 0.05, firstStep: 0.01, shouldStop: stop });
    G.forEach((gr, k) => gr.theta.set(res.x.subarray(20 * k, 20 * k + 20)));
    // T and the residual B are degenerate in their isotropic part: move it so that T stays positive (as deposited TLS should)
    for (const gr of G) {
      const t = gr.theta, ev = RF.eigSym3([t[0], t[3], t[4], t[3], t[1], t[5], t[4], t[5], t[2]]).values, m = Math.min(...ev);
      if (m >= 0) continue;
      let room = Infinity; for (const i of gr.atoms) room = Math.min(room, tls.resid[i] - 0.5 / E8);
      const sh = Math.max(0, Math.min(-m, room));
      t[0] += sh; t[1] += sh; t[2] += sh; for (const i of gr.atoms) tls.resid[i] -= sh;
    }
    tlsApply(); RF.fixAdp(store.U, store.aniso, store.n);
    return res;
  }

  // ---- weights from gradient norms
  async function estimateWxyz() {
    const n3 = 3 * store.n;
    const gx = new Float64Array(n3);
    await xrayXYZ(store.xyz, gx, 1);
    let nx = 0; for (let i = 0; i < n3; i++) nx += gx[i] * gx[i];
    // geometry gradient on a slightly shaken copy (phenix-style), so an ideal model still gives a scale
    const rng = MR.mulberry32(17);
    const xs = Float64Array.from(store.xyz); for (let i = 0; i < n3; i++) xs[i] += 0.05 * MR.gauss(rng);
    const gg = new Float64Array(n3);
    RF.geomTarget(top, xs, gg); RF.nonbondedTarget(nb, xs, gg);
    let ng = 0; for (let i = 0; i < n3; i++) ng += gg[i] * gg[i];
    return Math.sqrt(ng / Math.max(nx, 1e-30));
  }
  async function estimateWadp() {
    const off = adpLayout();
    const v = uToV(off);
    const gx = new Float64Array(v.length);
    // X-ray gradient only
    vToU(v, off, store.U);
    const frac = RF.packAtoms(store, cell);
    const Fc = await backend.fcalc(frac, store.U, store.occ, store.aniso);
    const ml = RF.mlTarget(data, RF.fmodel(data, Fc, S.Fm, S.sc), S.sc, S.ab, true);
    const gr = await backend.gradient(frac, store.U, store.occ, store.aniso, ml.G);
    let nx = 0; for (let i = 0; i < store.n; i++) { const t = store.aniso[i] ? gr.gU[6 * i] + gr.gU[6 * i + 1] + gr.gU[6 * i + 2] : gr.gU[6 * i]; nx += (t / E8) ** 2; }
    // restraint gradient with B perturbed by ±10%
    const rng = MR.mulberry32(23);
    const U2 = Float64Array.from(store.U);
    for (let i = 0; i < store.n; i++) { const f = 1 + 0.1 * MR.gauss(rng); for (let q = 0; q < 6; q++) U2[6 * i + q] *= f; }
    const gU = new Float64Array(6 * store.n);
    RF.adpTarget(top, store, U2, gU, {});
    let ng = 0; for (let i = 0; i < store.n; i++) ng += ((gU[6 * i] + gU[6 * i + 1] + gU[6 * i + 2]) / E8) ** 2;
    return Math.sqrt(ng / Math.max(nx, 1e-30));
  }

  // ---- statistics record
  const history = [];
  function record(label, extra = {}) {
    const r = RF.rfactors(data, S.Fmod);
    const g = geomStats();
    const b = bStats();
    const rec = {
      label, rwork: r.rwork, rfree: r.rfree, bond: g.bond.rms, angle: g.angle.rms, chir: g.chir.rms, plane: g.plane.rms, tors: g.tors.rms,
      clashes: g.nonbonded ? g.nonbonded.clashes : 0, worstNB: g.nonbonded ? g.nonbonded.worst : 0,
      ncsRms: g.ncs ? g.ncs.rms : null, tls: !!tls, bmean: b.mean, bwater: b.water, nAniso: b.nAniso, rmsDB: g.adp.rmsDeltaB, rmsRB: g.adp.rmsRigidBond,
      nWater: store.atoms.reduce((a, x) => a + (RF.WATERS.has(x.resName) ? 1 : 0), 0), ksol: S.sc.ksol, bsol: S.sc.bsol, fom: null, time: (Date.now() - T0) / 1000, ...extra,
    };
    history.push(rec);
    log(`  ⇒ ${label === 'start' ? 'Start' : label === 'final' ? 'Final' : 'After cycle ' + label}: R-work ${(rec.rwork * 100).toFixed(2)}%  R-free ${(rec.rfree * 100).toFixed(2)}%  bonds ${rec.bond.toFixed(4)} Å  angles ${rec.angle.toFixed(2)}°  <B> ${rec.bmean.toFixed(1)}${rec.nAniso ? '  aniso ' + rec.nAniso : ''}  clashes ${rec.clashes}`);
    if (ui.cycle) ui.cycle(rec, history);
    return rec;
  }

  // ---- initial state
  await stage('Bulk solvent and scaling', 0.03);
  step('Step 3 · Bulk solvent, scaling and starting statistics');
  nb = RF.buildNonbonded(store, top, cell, data.ops);
  log(`  Non-bonded pairs: ${nb.pairs.length} (with ${nb.images.length} symmetry/lattice images of the model).`);
  await updateAll(true);
  log(`  Bulk solvent: k_sol ${S.sc.ksol.toFixed(3)} e/Å³, B_sol ${S.sc.bsol.toFixed(1)} Å², solvent fraction ${(S.mask.fraction * 100).toFixed(1)}% (grid ${S.mask.N.join('×')}). Overall anisotropic B (Å²): ${S.sc.Bani.map((v) => v.toFixed(2)).join(' ')}.`);
  log(`  ML parameters: α and β in ${S.ab.perBin.alpha.length} resolution bins from the free set; ⟨α⟩ ${mean(S.ab.perBin.alpha).toFixed(3)}.`);
  const start = record('start');

  // ---- ADP mode
  let mode = opts.adpMode || 'auto';
  if (mode === 'auto') mode = dmin <= 1.2 ? 'aniso' : dmin <= 1.8 ? 'mixed' : 'iso';
  const tlsWanted = opts.tls === 'chain' || (opts.tls === 'auto' && dmin > 1.8);
  if (tlsWanted) mode = 'iso';
  const inputAniso = store.aniso.reduce((a, b) => a + b, 0);
  step('Step 4 · Refinement protocol');
  const Uinput = inputAniso ? Float64Array.from(store.U) : null, anisoInput = inputAniso ? Uint8Array.from(store.aniso) : null;
  if (mode === 'iso' && inputAniso) { store.aniso.fill(0); RF.fixAdp(store.U, store.aniso, store.n); log(`  Input ANISOU records converted to isotropic B (ADP mode: isotropic).`); }
  log(`  ADP model: ${mode === 'iso' ? 'isotropic' : mode === 'aniso' ? 'anisotropic for all non-water atoms (tested against isotropic by R-free)' : 'mixed — anisotropic for well-determined atoms only (tested against isotropic by R-free)'}${(opts.adpMode || 'auto') === 'auto' ? ' (chosen automatically for ' + dmin.toFixed(2) + ' Å)' : ''}.`);
  if (tlsWanted) {
    setupTLS(null);
    if (tls.groups.length && Uinput) {
      const nf = tlsFromInput(Uinput, anisoInput);
      if (nf) { tls.fromInput = true; S.Fc = await computeFc(); S.Fmod = RF.fmodel(data, S.Fc, S.Fm, S.sc); const rr = RF.rfactors(data, S.Fmod); log(`  TLS: starting parameters fitted to the input ANISOU records of ${nf} group${nf > 1 ? 's' : ''} (least squares, total U = TLS + isotropic residual); R-work ${(100 * rr.rwork).toFixed(2)}%, R-free ${(100 * rr.rfree).toFixed(2)}%.`); }
    }
    if (tls.groups.length) log(`  TLS: ${tls.groups.length} group${tls.groups.length > 1 ? 's' : ''} (one per chain: ${tls.groups.map((g) => g.chain + ' ' + g.atoms.length + ' atoms').join(', ')}), 20 parameters each, refined in every macrocycle together with an isotropic residual B per atom. Waters are outside the TLS groups.`);
    else { tls = null; log('  TLS: no chain with ≥ 30 polymer atoms; TLS not used.'); }
  }
  let adpDecided = mode === 'iso';
  const adpDecision = { mode, tested: false };

  // ---- weights
  let ca = 1.0, wxCur = null;
  const tBond = targetBondRmsd(dmin);
  const nCycles = Math.max(1, opts.cycles || 5);
  const xyzIter = opts.xyzIter || 25, adpIter = opts.adpIter || 25;
  let wxFixed = typeof opts.wxyz === 'number' ? opts.wxyz : null, waFixed = typeof opts.wadp === 'number' ? opts.wadp : null;

  // ADP step: TLS (when used), then the per-atom B-factors (or residuals)
  async function adpPhase(label) {
    let wa = null, resB = null;

    wa = waFixed != null ? waFixed : ca * (opts.waScale || 1) * await estimateWadp();
    if (opts.debug) log(`debug: wa ${wa.toFixed(3)} wx ${wxCur}`);
    if (tls) {
      await stage(`Cycle ${label}: TLS`, null);
      const r0 = await tlsStep(wa, Math.max(8, Math.round(adpIter * 0.6)));
      S.Fc = await computeFc(); S.Fmod = RF.fmodel(data, S.Fc, S.Fm, S.sc);
      const rr = RF.rfactors(data, S.Fmod);
      log(`  TLS: ${r0.iterations} steps on ${tls.groups.length * 20} parameters; R-work ${(100 * rr.rwork).toFixed(2)}%, R-free ${(100 * rr.rfree).toFixed(2)}%.`);
    }
    await stage(`Cycle ${label}: B-factors`, null);
    const off = adpLayout();
    const bBefore = bStats().mean;
    // guard (work set only): a B-factor step that makes R-work worse has too little X-ray weight; redo it with more, else undo it
    if (tls) { S.Fc = await computeFc(); S.sc = RF.fitScales(data, S.Fc, S.Fm); S.Fmod = RF.fmodel(data, S.Fc, S.Fm, S.sc); }
    const rw0 = RF.rfactors(data, S.Fmod).rwork, U0 = Float64Array.from(store.U), res0 = tls ? Float64Array.from(tls.resid) : null;
    for (let attempt = 0; attempt < 3; attempt++) {
      resB = await RF.lbfgs((v, g) => adpTargetFn(v, g, off, wa), uToV(off), {
        maxIter: adpIter, maxShift: 15, firstStep: 1.0, shouldStop: stop,
        project: (v) => { if (tls) for (let i = 0; i < store.n; i++) if (isTLS(i)) v[off[i]] = Math.max(v[off[i]], 1.0); vToU(v, off, store.U); RF.fixAdp(store.U, store.aniso, store.n); const w = uToV(off); v.set(w); },
      });
      vToU(resB.x, off, store.U); RF.fixAdp(store.U, store.aniso, store.n);
      S.Fc = await computeFc(); S.sc = RF.fitScales(data, S.Fc, S.Fm); S.Fmod = RF.fmodel(data, S.Fc, S.Fm, S.sc);
      const rw1 = RF.rfactors(data, S.Fmod).rwork;
      if (rw1 <= rw0 + 0.002 || waFixed != null) break;
      store.U.set(U0); if (res0) tls.resid.set(res0);
      if (attempt === 2) { S.Fc = await computeFc(); S.sc = RF.fitScales(data, S.Fc, S.Fm); S.Fmod = RF.fmodel(data, S.Fc, S.Fm, S.sc); log(`  B-factors: the step raised R-work (${(100 * rw0).toFixed(2)}% → ${(100 * rw1).toFixed(2)}%) even with more X-ray weight; B-factors left as they were.`); resB = { iterations: 0 }; break; }
      log(`  B-factors: R-work rose ${(100 * rw0).toFixed(2)}% → ${(100 * rw1).toFixed(2)}% with weight ${wa.toFixed(1)}; repeated with ${(4 * wa).toFixed(1)}.`);
      wa *= 4; ca *= 4;
    }
    S.ab = RF.estimateAlphaBeta(data, S.Fmod);
    const nAn = store.aniso.reduce((a, b) => a + b, 0);
    log(`  B-factors: ${resB.iterations} steps with weight ${wa.toFixed(3)} on ${off[store.n]} parameters (${store.n - nAn} isotropic${nAn ? ', ' + nAn + ' anisotropic' : ''} atoms); ⟨B⟩ ${bBefore.toFixed(1)} → ${bStats().mean.toFixed(1)} Å².`);
    return { wa, resB };
  }
  async function macrocycle(c, label, doAdp = true) {
    step(`Macrocycle ${label} of ${nCycles}`);
    if (c > 1) {
      nb = RF.buildNonbonded(store, top, cell, data.ops); await updateAll(true);
      const r0 = RF.rfactors(data, S.Fmod);
      log(`  Scaling: mask and bulk solvent updated (k_sol ${S.sc.ksol.toFixed(3)} e/Å³, B_sol ${S.sc.bsol.toFixed(1)} Å², solvent ${(S.mask.fraction * 100).toFixed(1)}%), α/β re-estimated; R-work ${(100 * r0.rwork).toFixed(2)}%, R-free ${(100 * r0.rfree).toFixed(2)}%.`);
    }
    if (ncs) { const a = RF.ncsActive(ncs, store.xyz); if (c > 1) log(`  NCS: ${a.nOn} torsions restrained, ${a.nOff} left free (|Δ| > 40°).`); }
    if (wxFixed == null && wxCur == null) { const wEst = await estimateWxyz(); wxCur = 0.02 * (opts.wxScale || 1) * wEst; log(`  X-ray weight from the gradient ratio: w_xyz = ${wxCur.toFixed(3)} (target bond RMSD ${tBond.toFixed(3)} Å at ${dmin.toFixed(2)} Å).`); }
    let wx = wxFixed != null ? wxFixed : wxCur;
    if (c === 1 && tls && !tls.fromInput && doAdp && !stop()) { log('  TLS and B-factors first (the TLS model starts from zero; coordinates are refined once it describes the data).'); await adpPhase(label); }
    await stage(`Cycle ${label}: coordinates`, null);
    // minimise in blocks; between blocks the X-ray weight is adapted to the bond-length target and to R-free
    const block = 5;
    let done = 0, its = 0;
    let rPrev = RF.rfactors(data, S.Fmod);
    let bPrev = (() => { const st0 = {}; RF.geomTarget(top, store.xyz, null, st0); return st0.bond.rms; })();
    const wHist = [];
    while (done < xyzIter && !stop()) {
      const nIt = Math.min(block, xyzIter - done);
      const res = await RF.lbfgs(async (x, g) => {
        const E = RF.geomTarget(top, x, g) + RF.nonbondedTarget(nb, x, g) + RF.ncsTarget(ncs, x, g);
        return E + await xrayXYZ(x, g, wx);
      }, Float64Array.from(store.xyz), { maxIter: nIt, maxShift: 0.3, firstStep: 0.05, shouldStop: stop });
      store.xyz.set(res.x);
      done += nIt; its += res.iterations;
      wHist.push(wx);
      if (wxFixed != null) { if (res.status === 'converged' || res.status === 'line-search') break; continue; }
      const st = {}; RF.geomTarget(top, store.xyz, null, st);
      const Fmod = RF.fmodel(data, S.lastFc, S.Fm, S.sc);
      const rNow = RF.rfactors(data, Fmod);
      const b = st.bond.rms;
      const wOld = wx;
      if (b > 1.25 * tBond && b > 0.9 * bPrev) wx *= Math.max(0.3, Math.min(0.8, (tBond / b) ** 2)); // geometry not improving: too much X-ray
      else if (rNow.rfree > rPrev.rfree + 0.002 && rNow.rwork < rPrev.rwork) wx *= 0.6; // over-fitting
      else if (b < 0.75 * tBond && rNow.rfree <= rPrev.rfree + 0.0005) wx *= Math.min(2.5, (tBond / Math.max(b, 1e-3)) ** 2);
      log(`  Coordinates, iterations ${done - nIt + 1}–${done}: ${res.iterations} steps, bonds ${b.toFixed(4)} Å, R-work ${(100 * rNow.rwork).toFixed(2)}%, R-free ${(100 * rNow.rfree).toFixed(2)}%${wx !== wOld ? `; w_xyz ${wOld.toFixed(3)} → ${wx.toFixed(3)} (${wx < wOld ? (b > 1.25 * tBond ? 'geometry too loose' : 'R-free rising') : 'geometry tighter than needed'})` : ''}.`);
      bPrev = b;
      rPrev = rNow;
      if (res.status === 'converged' && Math.abs(wx - wHist[wHist.length - 1]) < 1e-12) break;
    }
    if (wxFixed == null) wxCur = wx;
    const res = { iterations: its };
    // refresh scales for the ADP step
    S.Fc = await computeFc(); S.sc = RF.fitScales(data, S.Fc, S.Fm); S.Fmod = RF.fmodel(data, S.Fc, S.Fm, S.sc); S.ab = RF.estimateAlphaBeta(data, S.Fmod);
    let wa = null, resB = null;
    if (doAdp && !stop()) ({ wa, resB } = await adpPhase(label));
    return record(label, { wx, wa, xyzIter: res.iterations, adpIter: resB ? resB.iterations : 0 });
  }

  // ---- ordered solvent
  const watersOn = opts.waters !== false && dmin <= 3.0;
  if (opts.waters !== false && dmin > 3.0) log(`  Waters: not updated at ${dmin.toFixed(2)} Å (needs 3.0 Å or better); input waters are refined as they are.`);
  else if (opts.waters === false) log('  Waters: automatic building is off; input waters are refined as they are.');
  else log(`  Waters: picked and validated from cycle 2 on (half-set cross-validation; the free set is not used).`);
  const waterLog = [];
  let lastWaterCycle = 0;
  async function rebuildModel(atoms) {
    store = RF.buildStore({ atoms, cryst: parsed.cryst, header: store.header }, { log: () => {} });
    top = RF.buildTopology(store, { log: () => {}, userLib: inp.userLib });
    elements = [...new Set(store.atoms.map(elOf).concat(['O']))];
    elIdx = Int32Array.from(store.atoms.map((a) => elements.indexOf(elOf(a))));
    if (backend.name !== 'CPU') {
      const dev = { device: backend.device, adapterName: backend.adapterName };
      backend.destroy();
      backend = await RF.makeGPU(data, elements, elIdx, dev);
    } else backend = RF.makeCPU(data, elements, elIdx);
    nb = RF.buildNonbonded(store, top, cell, data.ops);
    if (ncs) setupNCS(true);
    if (tls) setupTLS(tls.groups);
    await updateAll(true);
  }
  async function waterStep(label, add) {
    await stage(`Waters: ${add ? 'picking and validating' : 'final check'}`, null);
    step(`Waters (${label === 'final' ? 'final check, removal only' : 'cycle ' + label + ': picking, half-set validation and pruning'})`);
    const rBefore = RF.rfactors(data, S.Fmod);
    const res = await RF.updateWaters({ data, store, S, add, log, protect: inputWaters, nResidues: top.residues.filter((r) => !RF.WATERS.has(r.resName)).length });
    const entry = { cycle: label, before: res.nWaterBefore, added: res.added.length, removed: res.removed.length, flagged: res.flagged.length, stats: res.stats,
      addedList: res.added.map((c) => ({ label: c.label, pos: c.pos.map((v) => +v.toFixed(3)), sigma: +c.sigma.toFixed(2), dL: +c.dL.toFixed(2), partners: c.partners, folds: c.folds, B: +c.B.toFixed(1) })),
      removedList: res.removed, keptList: res.kept || [], flaggedList: res.flagged.map((f) => ({ pos: f.pos.map((v) => +v.toFixed(3)), sigma: +f.sigma.toFixed(1), d: +f.d.toFixed(2) })), rfreeBefore: rBefore.rfree, rworkBefore: rBefore.rwork };
    if (res.added.length || res.removed.length) await rebuildModel(res.atoms);
    const rAfter = RF.rfactors(data, S.Fmod);
    entry.after = store.atoms.filter((a) => RF.WATERS.has(a.resName)).length;
    entry.rfreeAfter = rAfter.rfree; entry.rworkAfter = rAfter.rwork;
    waterLog.push(entry);
    const st = res.stats;
    log(`  Waters (${label}): ${entry.before} → ${entry.after}; +${entry.added} new${add ? ` (${st.candidates} difference peaks ≥ 2.5σ in the two half maps, ${st.geometry} with water-like contacts, ${st.crossValidated} confirmed by the independent half, ${st.bothHalves} of them found in both halves)` : ''}, −${entry.removed} removed${res.removed.length ? ' (' + res.removed.slice(0, 6).map((x) => x.label + ': ' + x.reasons.join(', ')).join('; ') + (res.removed.length > 6 ? '; …' : '') + ')' : ''}.${res.flagged.length ? ` ${res.flagged.length} strong peak${res.flagged.length > 1 ? 's' : ''} at 1.9–2.35 Å from O/N left empty: possible metal ion${res.flagged.length > 1 ? 's' : ''}, check in Coot.` : ''} R-free ${(100 * rBefore.rfree).toFixed(2)}% → ${(100 * rAfter.rfree).toFixed(2)}% before refinement.`);
    if (res.kept && res.kept.length) log(`  Kept ${res.kept.length} water${res.kept.length > 1 ? 's' : ''} from your input model although the evidence is weak (${res.kept.slice(0, 6).map((x) => x.label + ': ' + x.reasons.join(', ')).join('; ')}${res.kept.length > 6 ? '; …' : ''}). Input waters are removed only for a clash or for no density with a negative difference peak; check these in the viewer.`);
  }

  let c = 1;
  let prev = start, bestCycle = null, keptCycle = null;
  while (c <= nCycles && !stop()) {
    if (watersOn && c >= 2 && lastWaterCycle < c) { lastWaterCycle = c; await waterStep(String(c), true); }
    if (!adpDecided && c >= 2) {
      // ---- cross-validated choice between isotropic and (mixed) anisotropic ADPs
      await stage('Choosing the ADP model', null);
      step(`ADP test at cycle ${c}: one macrocycle with isotropic ADPs and one with anisotropic ADPs from the same start`);
      const sel = selectAniso(mode);
      if (!sel.n) { log('  No atoms qualify for anisotropic ADPs; staying isotropic.'); adpDecided = true; Object.assign(adpDecision, { tested: false, chosen: 'iso', reason: 'no eligible atoms' }); continue; }
      const snap = snapshot();
      const keepW = wxCur, keepCa = ca;
      // trial A: isotropic
      const recIso = await macrocycle(c, `${c} (iso)`);
      const snapIso = snapshot(); const hIso = history.length;
      // trial B: anisotropic for the selection
      const wIso = wxCur, caIso = ca;
      restore(snap); wxCur = keepW; ca = keepCa;
      for (const i of sel.atoms) { store.aniso[i] = 1; }
      const recAni = await macrocycle(c, `${c} (aniso)`);
      const gain = recIso.rfree - recAni.rfree;
      // R-free noise grows with R-free and shrinks with the size of the test set
      const thr = Math.max(0.001, 0.5 * recIso.rfree / Math.sqrt(Math.max(1, data.nFree)));
      Object.assign(adpDecision, { tested: true, nCandidates: sel.n, ratioAniso: sel.ratio, rfreeIso: recIso.rfree, rfreeAniso: recAni.rfree, rworkIso: recIso.rwork, rworkAniso: recAni.rwork, threshold: thr, reason: sel.reason });
      if (gain > thr) {
        adpDecision.chosen = mode;
        log(`  ADP test: anisotropic ADPs for ${sel.n} atoms lower R-free by ${(gain * 100).toFixed(2)} points (${(recIso.rfree * 100).toFixed(2)}% → ${(recAni.rfree * 100).toFixed(2)}%) — kept.`);
      } else {
        adpDecision.chosen = 'iso';
        restore(snapIso); wxCur = wIso; ca = caIso;
        log(`  ADP test: anisotropic ADPs ${gain > 0 ? 'lower R-free by only ' + (gain * 100).toFixed(2) + ' points' : 'do not lower R-free (' + (recIso.rfree * 100).toFixed(2) + '% iso vs ' + (recAni.rfree * 100).toFixed(2) + '% aniso)'} — staying isotropic.`);
        await updateAll(true);
        history.push(Object.assign({}, recIso, { label: `${c} (iso, kept)` }));
      }
      adpDecided = true;
      prev = history[history.length - 1];
      c++;
      continue;
    }
    const rec = await macrocycle(c, String(c));
    // adapt weights: bond rmsd towards target; reduce if R-free rises with a large gap
    if (rec.rfree - rec.rwork > gapLimit(dmin) && rec.rfree > prev.rfree - 0.0005) { if (wxFixed == null) wxCur *= 0.8; if (waFixed == null) ca *= 0.7; }
    /* Over-fitting guard across cycles: R-work down and R-free up by more than its noise (≈ 0.3% for a few hundred test
     * reflections) means the X-ray term is pulling the model into the noise; the weight is lowered for the next cycle.
     * The cycle with the lowest R-free is remembered: if the last cycle ends above it, that model is the one kept. */
    if (rec.rfree > prev.rfree + 0.003 && rec.rwork < prev.rwork - 0.001 && wxFixed == null) { wxCur *= 0.7; log(`  R-free rose from ${(100 * prev.rfree).toFixed(2)}% to ${(100 * rec.rfree).toFixed(2)}% while R-work fell: X-ray weight lowered to ${wxCur.toFixed(3)} for the next cycle.`); }
    if (!bestCycle || rec.rfree < bestCycle.rfree - 1e-4) bestCycle = { rfree: rec.rfree, rwork: rec.rwork, cycle: c, snap: snapshot(), n: store.n };
    prev = rec;
    c++;
    await tick();
  }

  function selectAniso(mode) {
    // eligible: not water, occupancy 1, no altloc, not H, protein/ligand heavy atoms
    S.coeffs = RF.mapCoefficients(data, S.Fmod, S.ab);
    const rho = mapAtAtoms(data, S.coeffs, store);
    const elig = [];
    const Bs = [];
    for (let i = 0; i < store.n; i++) {
      const a = store.atoms[i];
      if (RF.WATERS.has(a.resName) || store.occ[i] < 0.99 || (a.altLoc && a.altLoc !== ' ')) continue;
      elig.push(i); Bs.push(RF.bIso(store.U, i));
    }
    const medB = median(Bs);
    // data-to-parameter limit: nWork / (4·n_iso + 9·n_aniso) ≥ ratioMin
    const ratioMin = 2.0;
    const kMax = Math.max(0, Math.floor((data.nWork / ratioMin - 4 * store.n) / 5));
    let cand = elig;
    let reason = '';
    if (mode === 'mixed') {
      // confidence: strong density at the atom and B not far above the median
      cand = elig.filter((i) => rho[i] >= 1.5 && RF.bIso(store.U, i) <= 1.5 * medB);
      cand.sort((p, q) => (RF.bIso(store.U, p) - RF.bIso(store.U, q)) || (rho[q] - rho[p]));
      reason = `ρ(2mFo−DFc) ≥ 1.5σ at the atom and B ≤ ${(1.5 * medB).toFixed(1)} Å²`;
    } else {
      cand = elig.slice().sort((p, q) => RF.bIso(store.U, p) - RF.bIso(store.U, q));
      reason = 'all non-water atoms with full occupancy and no alternate conformations';
    }
    let atoms = cand;
    if (cand.length > kMax) { atoms = cand.slice(0, kMax); reason += `; limited to ${kMax} atoms by the data-to-parameter ratio (≥ ${ratioMin})`; }
    const ratio = data.nWork / (4 * store.n + 5 * atoms.length);
    log(`  ADP selection: ${atoms.length} of ${elig.length} eligible atoms (${reason}); observations/parameters = ${ratio.toFixed(2)}.`);
    return { atoms, n: atoms.length, ratio, reason };
  }

  // ---- final
  if (bestCycle && bestCycle.n === store.n && !stop()) {
    const cur = RF.rfactors(data, S.Fmod);
    if (cur.rfree > bestCycle.rfree + 0.003) {
      restore(bestCycle.snap);
      S.Fc = await computeFc(); S.sc = RF.fitScales(data, S.Fc, S.Fm); S.Fmod = RF.fmodel(data, S.Fc, S.Fm, S.sc); S.ab = RF.estimateAlphaBeta(data, S.Fmod);
      const r2 = RF.rfactors(data, S.Fmod);
      log(`  The last cycle ended with R-free ${(100 * cur.rfree).toFixed(2)}% but cycle ${bestCycle.cycle} had ${(100 * bestCycle.rfree).toFixed(2)}%: the model of cycle ${bestCycle.cycle} is kept (R-work ${(100 * r2.rwork).toFixed(2)}%, R-free ${(100 * r2.rfree).toFixed(2)}%); the later cycles were fitting noise.`);
      keptCycle = bestCycle.cycle;
    }
  }
  if (watersOn && nCycles >= 2 && !stop()) await waterStep('final', false);
  await stage('Final structure factors and maps', 0.97);
  step('Step 5 · Final model, maps and validation');
  nb = RF.buildNonbonded(store, top, cell, data.ops);
  await updateAll(true);
  log(`  Final scaling: k_sol ${S.sc.ksol.toFixed(3)} e/Å³, B_sol ${S.sc.bsol.toFixed(1)} Å², overall anisotropic B ${S.sc.Bani.map((v) => v.toFixed(2)).join(' ')} Å².`);
  const fin = record('final');
  const coeffs = RF.mapCoefficients(data, S.Fmod, S.ab);
  log(`  Map coefficients: 2mFo−DFc and mFo−DFc (σA-weighted, missing Fo filled with DFc in 2mFo−DFc); ⟨FOM⟩ ${coeffs.meanFOM.toFixed(3)}.`);
  const bins = RF.rByBin(data, S.Fmod);
  log('  R-factors by resolution:');
  log('      d range (Å)      n work  n free   R-work   R-free');
  for (const b of bins) log(`    ${(b.d[0].toFixed(2) + '–' + b.d[1].toFixed(2)).padEnd(15)} ${String(b.nwork).padStart(7)} ${String(b.nfree).padStart(7)}   ${(100 * b.rwork).toFixed(2).padStart(6)}%  ${isFinite(b.rfree) ? (100 * b.rfree).toFixed(2).padStart(6) + '%' : '     —'}`);
  const rama = ramachandran(store, top);
  const geo = geomStats();
  log(`  Geometry: bonds ${geo.bond.rms.toFixed(4)} Å (max ${geo.bond.max.toFixed(3)}), angles ${geo.angle.rms.toFixed(2)}° (max ${geo.angle.max.toFixed(1)}), chirality ${geo.chir.rms.toFixed(3)} Å³, planes ${geo.plane.rms.toFixed(3)} Å, torsions ${geo.tors.rms.toFixed(1)}°; ${geo.nonbonded ? geo.nonbonded.clashes : 0} non-bonded overlaps > 0.4 Å (worst ${geo.nonbonded ? geo.nonbonded.worst.toFixed(2) : '0'} Å).`);
  log(`  Ramachandran: ${rama.n ? (100 * rama.core / rama.n).toFixed(1) : '—'}% favoured, ${rama.n ? (100 * rama.allowed / rama.n).toFixed(1) : '—'}% allowed, ${rama.outlier} outliers${rama.list.length ? ' (' + rama.list.slice(0, 10).join(', ') + ')' : ''}.`);

  const out = { tls, ncs: ncs ? { groups: ncs.groups, nTors: ncs.tors.length, nOff: ncs.tors.filter((t) => t.on === false).length } : null, data, store, top, history, start, final: fin, waterLog, watersOn, coeffs, bins, rama, geo, scales: S.sc, ab: S.ab, adpDecision, mode, log: logLines, backendName: backend.name + (backend.adapterName ? ' (' + backend.adapterName + ')' : ''), elapsed: (Date.now() - T0) / 1000, S, modelName: inp.modelName };
  try {
    out.table1 = RF.table1(out);
    const rot = out.table1.rotamers;
    if (rot && rot.n) log(`  Side-chain rotamers: ${rot.outliers} of ${rot.n} (${(100 * rot.outliers / rot.n).toFixed(1)}%) more than 40° from every library rotamer${rot.list.length ? ' (' + rot.list.slice(0, 8).join(', ') + ')' : ''}.`);
    log('  Table 1 (publication statistics) is ready; values in parentheses are for ' + out.table1.outerLabel + '.');
  } catch (e) { log('  Table 1 could not be built: ' + e.message); }
  log(`Done in ${((Date.now() - T0) / 1000).toFixed(1)} s.`);
  out.pdbText = RF.writePDB(store, cell, data.spgName, remarkLines(out));
  out.cifText = RF.writeMmcif(store, cell, data.spgName, { name: (inp.modelName || 'model').replace(/\.[^.]+$/, '') + '_refined', version: VERSION, refine: cifRefine(out) });
  out.mtzBuffer = await outputMTZ(out, backend, elements, elIdx);
  if (backend.destroy && backend.name !== 'CPU' && !opts.keepBackend) backend.destroy();
  return out;
}

function remarkLines(o) {
  const f = o.final, d = o.data;
  const L = [];
  L.push('REFINEMENT.');
  L.push(`  PROGRAM     : SEXTANT REFINE ${VERSION} (GNU AGPL-3.0)`);
  L.push(`  LICENCE     : GNU AGPL-3.0, OPEN SOURCE`);
  L.push(`  CITATION    : DOI 10.64898/2026.11.24.768798`);
  L.push(`  REFINEMENT TARGET : MAXIMUM LIKELIHOOD (AMPLITUDES)`);
  L.push(`  RESOLUTION RANGE HIGH (ANGSTROMS) : ${d.dmin.toFixed(2)}`);
  L.push(`  RESOLUTION RANGE LOW  (ANGSTROMS) : ${d.dmax.toFixed(2)}`);
  L.push(`  NUMBER OF REFLECTIONS             : ${d.n}`);
  L.push(`  R VALUE            (WORKING SET) : ${f.rwork.toFixed(4)}`);
  L.push(`  FREE R VALUE                     : ${f.rfree.toFixed(4)}`);
  L.push(`  FREE R VALUE TEST SET COUNT      : ${d.nFree}`);
  L.push(`  BULK SOLVENT: K_SOL ${o.scales.ksol.toFixed(3)} B_SOL ${o.scales.bsol.toFixed(1)}`);
  L.push(`  RMSD BONDS (A) : ${f.bond.toFixed(4)}   RMSD ANGLES (DEG) : ${f.angle.toFixed(3)}`);
  L.push(`  MEAN B VALUE (OVERALL, A**2) : ${f.bmean.toFixed(2)}`);
  L.push(`  ANISOTROPIC ATOMS : ${f.nAniso}${o.tls ? ' (TOTAL U FROM TLS + RESIDUAL)' : ''}`);
  if (o.ncs) L.push(`  NCS: TORSION-ANGLE RESTRAINTS, CHAINS ${o.ncs.groups.map((g) => g.join('/')).join(', ')}`);
  for (const l of RF.tlsRemarks(o.tls)) L.push(l);
  return L;
}
function cifRefine(o) {
  const f = o.final, d = o.data;
  return [['pdbx_refine_id', 'X-RAY DIFFRACTION'], ['ls_d_res_high', d.dmin.toFixed(3)], ['ls_d_res_low', d.dmax.toFixed(3)], ['ls_number_reflns_obs', d.n],
    ['ls_number_reflns_R_free', d.nFree], ['ls_R_factor_R_work', f.rwork.toFixed(4)], ['ls_R_factor_R_free', f.rfree.toFixed(4)], ['solvent_model_param_ksol', o.scales.ksol.toFixed(3)],
    ['solvent_model_param_bsol', o.scales.bsol.toFixed(2)], ['B_iso_mean', f.bmean.toFixed(2)], ['pdbx_ls_cross_valid_method', 'FREE R-VALUE']];
}

// MTZ with the input observations and flags plus FWT/PHWT, DELFWT/PHDELWT, FOM, FMODEL; missing Fobs filled with D·Fmodel in FWT.
async function outputMTZ(o, backend, elements, elIdx) {
  const d = o.data, mtz = d.mtz, nc = mtz.ncol, n = mtz.nref, D = mtz.data;
  const ih = mtz.columns.findIndex((c) => c.type === 'H');
  // all reflections in range (observed or not), excluding absences
  const rows = d.allRows.filter((e) => !e.absent && e.s2 <= 1 / (d.dmin * d.dmin) * (1 + 1e-6));
  const all = { cell: d.cell, ops: d.ops, n: rows.length, hkl: new Int32Array(3 * rows.length), s2: new Float64Array(rows.length), free: new Uint8Array(rows.length), eps: new Float64Array(rows.length), centric: new Uint8Array(rows.length), dmin: d.dmin };
  rows.forEach((e, i) => { all.hkl.set([e.h, e.k, e.l], 3 * i); all.s2[i] = e.s2; all.eps[i] = e.eps; all.centric[i] = e.centric ? 1 : 0; });
  const be = RF.makeCPU === undefined ? null : null;
  let Fc;
  const gpuAll = backend.name !== 'CPU' && RF.makeGPU ? await RF.makeGPU(all, elements, elIdx, { device: backend.device, adapterName: backend.adapterName }) : null;
  const eng = gpuAll || RF.makeCPU(all, elements, elIdx);
  Fc = await eng.fcalc(RF.packAtoms(o.store, d.cell), o.store.U, o.store.occ, o.store.aniso);
  if (gpuAll) gpuAll.destroy();
  const Fm = RF.fmaskFromGrid(RF.solventMask(o.store, all, {}), all);
  // scales for this set
  const MT = MR.M3.T(d.cell.M);
  const sc = o.scales;
  const pos = new Map(); rows.forEach((e, i) => pos.set(e.r, i));
  const obsIndex = new Map(); for (let r = 0; r < d.n; r++) obsIndex.set(d.row[r], r);
  const cols = {
    FWT: new Float32Array(n).fill(NaN), PHWT: new Float32Array(n).fill(NaN), DELFWT: new Float32Array(n).fill(NaN), PHDELWT: new Float32Array(n).fill(NaN),
    FOM: new Float32Array(n).fill(NaN), FMODEL: new Float32Array(n).fill(NaN), PHIFMODEL: new Float32Array(n).fill(NaN), FP: new Float32Array(n).fill(NaN), SIGFP: new Float32Array(n).fill(NaN),
  };
  const alphaAt = (s2) => interp(o.ab.perBin.s2, o.ab.perBin.alpha, s2);
  for (let i = 0; i < rows.length; i++) {
    const e = rows[i], r = e.r;
    const q = MR.M3.vec(MT, [e.h, e.k, e.l]);
    const qUq = sc.Uani[0] * q[0] * q[0] + sc.Uani[1] * q[1] * q[1] + sc.Uani[2] * q[2] * q[2] + 2 * (sc.Uani[3] * q[0] * q[1] + sc.Uani[4] * q[0] * q[2] + sc.Uani[5] * q[1] * q[2]);
    const kT = sc.k * Math.exp(-2 * Math.PI * Math.PI * qUq), kM = sc.ksol * Math.exp(-sc.bsol * e.s2 / 4);
    const fr = kT * (Fc[2 * i] + kM * Fm[2 * i]), fi = kT * (Fc[2 * i + 1] + kM * Fm[2 * i + 1]);
    const fm = Math.hypot(fr, fi), ph = ((Math.atan2(fi, fr) * 180 / Math.PI) % 360 + 360) % 360;
    cols.FMODEL[r] = fm; cols.PHIFMODEL[r] = ph;
    const oi = obsIndex.get(r);
    if (oi !== undefined) {
      cols.FWT[r] = o.coeffs.FWT[oi]; cols.PHWT[r] = o.coeffs.PHWT[oi];
      cols.DELFWT[r] = o.coeffs.DELFWT[oi]; cols.PHDELWT[r] = o.coeffs.PHDELWT[oi]; cols.FOM[r] = o.coeffs.FOM[oi];
      cols.FP[r] = d.F[oi]; cols.SIGFP[r] = d.sF[oi];
    } else {
      cols.FWT[r] = alphaAt(e.s2) * fm; cols.PHWT[r] = ph; cols.DELFWT[r] = 0; cols.PHDELWT[r] = ph;
    }
  }
  // assemble: original columns minus stale map coefficients, then ours
  const keep = new Set([d.choice.index, d.choice.sigIndex, d.freeCol]);
  const drop = new Set();
  mtz.columns.forEach((c, j) => {
    if (keep.has(j)) return;
    if (c.type === 'P' || c.type === 'A' || c.type === 'W') { drop.add(j); if (c.type === 'P' && j > 0 && mtz.columns[j - 1].type === 'F' && !keep.has(j - 1)) drop.add(j - 1); }
  });
  const order = [ih, ih + 1, ih + 2].concat(mtz.columns.map((_, j) => j).filter((j) => (j < ih || j > ih + 2) && !drop.has(j)));
  const out = [], used = new Set();
  const colData = (j) => { const a = new Float32Array(n); for (let r = 0; r < n; r++) a[r] = D[r * nc + j]; return a; };
  for (const j of order) { const c = mtz.columns[j]; out.push({ label: c.label, type: c.type, data: colData(j) }); used.add(c.label.toUpperCase()); }
  const uniq = (lab) => { let l = lab; for (let i = 2; used.has(l.toUpperCase()); i++) l = lab + '_' + i; used.add(l.toUpperCase()); return l; };
  const added = [];
  const add = (label, type, data) => { const l = uniq(label); out.push({ label: l, type, data }); added.push(l); };
  if (d.choice.intensity) { add('F_FW', 'F', cols.FP); add('SIGF_FW', 'Q', cols.SIGFP); }
  if (d.freeGenerated) {
    const fl = new Float32Array(n); for (const e of d.allRows) fl[e.r] = e.flagVal; add('FreeR_flag', 'I', fl);
  }
  add('FWT', 'F', cols.FWT); add('PHWT', 'P', cols.PHWT);
  add('DELFWT', 'F', cols.DELFWT); add('PHDELWT', 'P', cols.PHDELWT);
  add('FOM', 'W', cols.FOM);
  add('FMODEL', 'F', cols.FMODEL); add('PHIFMODEL', 'P', cols.PHIFMODEL);
  o.mtzAdded = added;
  return MR.writeMTZ({ cell: mtz.cell, symops: mtz.symops, spgName: mtz.spgName || 'P 1', spgNumber: mtz.spgNumber, syminf: mtz.syminf, columns: out, title: 'Sextant Refine ' + VERSION + ' GNU AGPL-3.0' });
}
function interp(xs, ys, x) {
  const n = xs.length;
  if (x <= xs[0]) return ys[0];
  if (x >= xs[n - 1]) return ys[n - 1];
  let b = 0; while (xs[b + 1] < x) b++;
  const f = (x - xs[b]) / (xs[b + 1] - xs[b]);
  return ys[b] * (1 - f) + ys[b + 1] * f;
}

RF.refine = refine;
RF.mapAtAtoms = mapAtAtoms;
RF.ramachandran = ramachandran;
RF.targetBondRmsd = targetBondRmsd;
if (typeof module !== 'undefined' && module.exports) module.exports = RF;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

/* Sextant Batch — pipeline for one data set (runs in a Web Worker, or in Node for tests).
 * Echo Life Sciences. Uses the Sextant MR core (MR) and the Sextant Refine engine (RF).
 *
 * Steps
 *   1  MR      — molecular replacement of the shared search model into this data set
 *   2  ligand  — refinement of the MR solution, ligand search in the 2mFo−DFc map (anchor-and-grow, Sextant Refine),
 *                the best pose per site merged, refinement again with the ligand
 *   3  refine  — refinement of the current model (after review / editing in the viewer); ligand metrics again
 */
(function (root) {
'use strict';
const BT = root.BT || (root.BT = {});
BT.VERSION = '0.4.6.2'; // bump on every change

const WATERS = new Set(['HOH', 'WAT', 'H2O', 'DOD', 'TIP', 'SOL']);
const OBS_NAMES = ['F', 'FP', 'FOBS', 'F-OBS', 'F_OBS', 'FMEAN', 'F-PK', 'IMEAN', 'I', 'IOBS', 'I-OBS', 'I_OBS'];
const CALC = /^(FC|FWT|DELFWT|2FOFC|FOFC|FMODEL|PH|FC_|FCTR|FOM|FX$)/i;

// ------------------------------------------------------------------ inputs
function pickObs(mtz, prefer) {
  const ch = MR.mtzColumnChoices(mtz).filter((c) => c.sigIndex >= 0 && !CALC.test(c.label));
  const all = ch.length ? ch : MR.mtzColumnChoices(mtz).filter((c) => !CALC.test(c.label));
  if (!all.length) throw new Error('No observed amplitude (F) or intensity (J) column with a σ in the MTZ.');
  const rank = (c) => { const k = OBS_NAMES.indexOf(c.label.toUpperCase()); return (k < 0 ? 50 : k) + ((prefer === 'I') === c.intensity ? 0 : 100); };
  return all.slice().sort((a, b) => rank(a) - rank(b))[0];
}
function crystOf(text) {
  const l = text.split('\n').find((s) => s.startsWith('CRYST1'));
  if (!l) return null;
  return { cell: [+l.slice(6, 15), +l.slice(15, 24), +l.slice(24, 33), +l.slice(33, 40), +l.slice(40, 47), +l.slice(47, 54)], spg: l.slice(55, 66).trim() };
}
/* the data set's own PDB (e.g. the deposited / previously refined model): statistics and ligand coordinates for comparison */
function depositedInfo(text, codes) {
  if (!text) return null;
  const num = (re) => { const m = re.exec(text); return m ? parseFloat(m[1]) : null; };
  const info = {
    rwork: num(/R VALUE\s+\(WORKING SET\)\s*:\s*([0-9.]+)/), rfree: num(/FREE R VALUE\s*:\s*([0-9.]+)/),
    dmin: num(/RESOLUTION RANGE HIGH \(ANGSTROMS\)\s*:\s*([0-9.]+)/),
    program: (/PROGRAM\s*:\s*(.+)/.exec(text) || [])[1] || null,
    cryst: crystOf(text), ligands: [], ca: [],
  };
  if (info.program) info.program = info.program.trim();
  const ligs = new Map();
  for (const l of text.split('\n')) {
    if (!(l.startsWith('ATOM  ') || l.startsWith('HETATM'))) continue;
    const name = l.slice(12, 16).trim(), resName = l.slice(17, 20).trim(), chain = l.slice(21, 22), resSeq = parseInt(l.slice(22, 26), 10);
    const alt = l[16];
    if (alt !== ' ' && alt !== 'A') continue;
    const p = [+l.slice(30, 38), +l.slice(38, 46), +l.slice(46, 54)];
    if (name === 'CA' && l.startsWith('ATOM')) info.ca.push({ chain, resSeq, resName, p });
    if (l.startsWith('HETATM') && !WATERS.has(resName) && (!codes || codes.includes(resName))) {
      const k = resName + '|' + chain + '|' + resSeq;
      if (!ligs.has(k)) ligs.set(k, { code: resName, chain, resSeq, atoms: [] });
      ligs.get(k).atoms.push({ name, p });
    }
  }
  info.ligands = Array.from(ligs.values());
  return info;
}
/* the protein of a model: ATOM records (and selenomethionine); ligands, waters and ions removed */
function proteinOnly(text) {
  return text.split('\n').filter((l) => {
    if (l.startsWith('ATOM  ')) return true;
    if (l.startsWith('HETATM') || l.startsWith('ANISOU')) return l.slice(17, 20).trim() === 'MSE';
    return /^(CRYST1|SCALE|TER|END)/.test(l);
  }).join('\n') + '\n';
}
/* 2mFo−DFc / mFo−DFc of a placed model without refinement (Sextant MR phasing), as compact coefficients for the viewer */
async function mrMaps(mtz, pdbText, dev, dmin, log) {
  try {
    const choice = pickObs(mtz, 'F');
    const model = MR.prepareModel(MR.parseCoordinates(pdbText), { polyAla: false, plddtCut: null, chains: null });
    const cell = MR.makeCell(mtz.cell);
    const pose = { q: [1, 0, 0, 0], t: MR.M3.vec(cell.M, model.center) }; // identity: the model is already placed
    let B = null;
    if (dev === 'gpu') { try { B = await MR.createGPUBackend(() => {}); } catch (e) { B = null; } }
    if (!B) B = MR.CPUBackend;
    const res = await MR.phasedMTZ(mtz, choice, model, [pose], B);
    if (B.destroy && B !== MR.CPUBackend) try { B.destroy(); } catch (e) { /* ignore */ }
    return packCoeffs(compactCoeffs(res.buffer, res.stats.added, dmin));
  } catch (e) { if (log) log('Maps of the MR solution could not be computed: ' + e.message); return null; }
}
/* Move each pose to the symmetry copy that sits on the model's own asymmetric unit.
 * The maps are periodic and the search covers the whole cell, so a pose can land in density that belongs next to a
 * symmetry mate. For every operator (and nearby lattice translation) the image with most ligand atoms within 4 Å of
 * model atoms is kept; ties go to the image closest to the model's centre. */
function relocateToAsu(cands, modelText, cellParams, ops) {
  const cell = MR.makeCell(cellParams);
  const P = [];
  for (const l of modelText.split('\n')) {
    if (!(l.startsWith('ATOM  ') || l.startsWith('HETATM'))) continue;
    const rn = l.slice(17, 20).trim(); if (WATERS.has(rn)) continue;
    const el = (l.slice(76, 78).trim() || l.slice(12, 14).trim()).toUpperCase(); if (el === 'H' || el === 'D') continue;
    P.push([+l.slice(30, 38), +l.slice(38, 46), +l.slice(46, 54)]);
  }
  if (!P.length) return { cands, moved: 0 };
  const G = 4.0, hash = new Map(), key = (x, y, z) => x + ',' + y + ',' + z;
  for (const p of P) { const k = key(Math.floor(p[0] / G), Math.floor(p[1] / G), Math.floor(p[2] / G)); if (!hash.has(k)) hash.set(k, []); hash.get(k).push(p); }
  const near = (q) => { const i = Math.floor(q[0] / G), j = Math.floor(q[1] / G), k = Math.floor(q[2] / G); for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) for (let c = -1; c <= 1; c++) { const L = hash.get(key(i + a, j + b, k + c)); if (L) for (const p of L) if ((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2 < 16) return true; } return false; };
  const mc = [0, 1, 2].map((q) => P.reduce((s, p) => s + p[q], 0) / P.length), fmc = MR.M3.vec(cell.M, mc);
  let moved = 0;
  const out = cands.map((c) => {
    const f = c.xyz.map((p) => MR.M3.vec(cell.M, p));
    let best = null;
    for (const op of ops) {
      const g = f.map((x) => applyOp(op, x));
      const gc = [0, 1, 2].map((r) => g.reduce((s, x) => s + x[r], 0) / g.length);
      const d0 = [0, 1, 2].map((r) => Math.round(fmc[r] - gc[r]));
      for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) for (let e = -1; e <= 1; e++) {
        const t = [d0[0] + a, d0[1] + b, d0[2] + e];
        const xyz = g.map((x) => cartOf(cell, [x[0] + t[0], x[1] + t[1], x[2] + t[2]]));
        let contacts = 0; for (const q of xyz) if (near(q)) contacts++;
        const ctr = [0, 1, 2].map((r) => xyz.reduce((s, x) => s + x[r], 0) / xyz.length);
        const dist = Math.hypot(ctr[0] - mc[0], ctr[1] - mc[1], ctr[2] - mc[2]);
        if (!best || contacts > best.contacts || (contacts === best.contacts && dist < best.dist - 1e-6)) best = { xyz, contacts, dist };
      }
    }
    const same = best.xyz.every((q, i) => Math.hypot(q[0] - c.xyz[i][0], q[1] - c.xyz[i][1], q[2] - c.xyz[i][2]) < 0.01);
    if (same) return Object.assign({}, c, { contacts: best.contacts });
    moved++;
    // waters listed for removal belonged to the old spot; the merge removes waters near the new spot anyway
    return Object.assign({}, c, { xyz: best.xyz.map((q) => q.map((v) => +v.toFixed(3))), contacts: best.contacts, removeKeys: [], movedBySymmetry: true });
  });
  return { cands: out, moved };
}
/* drop poses that are a crystallographic symmetry copy of a better pose (same ligand, matched atoms within 1.5 Å r.m.s.) */
function symDedupe(cands, cellParams, ops) {
  const cell = MR.makeCell(cellParams), out = [];
  const frac = (p) => MR.M3.vec(cell.M, p);
  for (const c of cands) {
    const fc = c.xyz.map(frac);
    const dup = out.some((o) => {
      if (o.code !== c.code || o.xyz.length !== c.xyz.length) return false;
      const fo = o.xyz.map(frac);
      for (const op of ops) {
        const g = fo.map((f) => applyOp(op, f));
        const d = [0, 1, 2].map((r) => Math.round(fc.reduce((s, f, i) => s + f[r] - g[i][r], 0) / g.length));
        let s2 = 0;
        for (let i = 0; i < g.length; i++) { const a = cartOf(cell, fc[i]), b = cartOf(cell, [g[i][0] + d[0], g[i][1] + d[1], g[i][2] + d[2]]); s2 += (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2; }
        if (Math.sqrt(s2 / g.length) < 1.5) return true;
      }
      return false;
    });
    if (!dup) out.push(c);
  }
  return out;
}
function dictCodes(texts) {
  const codes = [];
  for (const t of texts || []) {
    try { for (const k of Object.keys(RF.parseUserDictionary(t.text))) if (!codes.includes(k)) codes.push(k); } catch (e) { /* not a restraint file */ }
  }
  return codes;
}
function userLibOf(dicts, log) {
  const lib = {};
  for (const t of dicts || []) { try { Object.assign(lib, RF.parseUserDictionary(t.text)); } catch (e) { if (log) log('Could not read ' + t.name + ': ' + e.message); } }
  return lib;
}

// ------------------------------------------------------------------ maps
function mtzCol(pm, l) { const j = pm.columns.findIndex((c) => c.label === l); if (j < 0) return null; const a = new Float32Array(pm.nref); for (let r = 0; r < pm.nref; r++) a[r] = pm.data[r * pm.ncol + j]; return a; }
/* compact map coefficients (2mFo−DFc and mFo−DFc) kept for the viewer: ~18 bytes per reflection */
function compactCoeffs(mtzBuf, added, dmin) {
  const pm = MR.parseMTZ(mtzBuf);
  const lab = (re) => (added || pm.columns.map((c) => c.label)).find((l) => re.test(l));
  const H = mtzCol(pm, 'H'), K = mtzCol(pm, 'K'), L = mtzCol(pm, 'L');
  const F1 = mtzCol(pm, lab(/^FWT/)), P1 = mtzCol(pm, lab(/^PHWT/)), F2 = mtzCol(pm, lab(/^DELFWT/)), P2 = mtzCol(pm, lab(/^PHDELWT/));
  const keep = [];
  for (let r = 0; r < pm.nref; r++) if (isFinite(F1[r]) && isFinite(P1[r])) keep.push(r);
  const n = keep.length;
  const h = new Int16Array(n), k = new Int16Array(n), l = new Int16Array(n), f1 = new Float32Array(n), f2 = new Float32Array(n), p1 = new Uint16Array(n), p2 = new Uint16Array(n);
  const q = (deg) => { let d = deg % 360; if (d < 0) d += 360; return Math.round(d / 360 * 65535) & 0xFFFF; };
  keep.forEach((r, i) => { h[i] = H[r]; k[i] = K[r]; l[i] = L[r]; f1[i] = F1[r]; p1[i] = q(P1[r]); f2[i] = isFinite(F2[r]) ? F2[r] : 0; p2[i] = isFinite(P2[r]) ? q(P2[r]) : 0; });
  if (!dmin) { const MT = MR.M3.T(MR.makeCell(pm.cell).M); let s2 = 0; for (let i = 0; i < n; i++) { const q = MR.M3.vec(MT, [h[i], k[i], l[i]]); s2 = Math.max(s2, q[0] * q[0] + q[1] * q[1] + q[2] * q[2]); } dmin = s2 > 0 ? 1 / Math.sqrt(s2) : 2; }
  return { n, h, k, l, f1, p1, f2, p2, cell: Array.from(pm.cell), ops: pm.symops.map((o) => ({ R: Array.from(o.R), t: Array.from(o.t) })), dmin };
}
/* serialise / restore compact coefficients as one ArrayBuffer (stored in IndexedDB and in exported jobs) */
function packCoeffs(c) {
  const head = new TextEncoder().encode(JSON.stringify({ n: c.n, cell: c.cell, ops: c.ops, dmin: c.dmin }));
  const pad = (x) => (x + 3) & ~3;
  const hl = pad(head.length), n = c.n;
  const off = { h: 8 + hl }; off.k = off.h + pad(2 * n); off.l = off.k + pad(2 * n); off.p1 = off.l + pad(2 * n); off.p2 = off.p1 + pad(2 * n); off.f1 = off.p2 + pad(2 * n); off.f2 = off.f1 + 4 * n;
  const buf = new ArrayBuffer(off.f2 + 4 * n), dv = new DataView(buf), u8 = new Uint8Array(buf);
  dv.setUint32(0, 0x53424331, true); dv.setUint32(4, head.length, true); u8.set(head, 8);
  new Int16Array(buf, off.h, n).set(c.h); new Int16Array(buf, off.k, n).set(c.k); new Int16Array(buf, off.l, n).set(c.l);
  new Uint16Array(buf, off.p1, n).set(c.p1); new Uint16Array(buf, off.p2, n).set(c.p2);
  new Float32Array(buf, off.f1, n).set(c.f1); new Float32Array(buf, off.f2, n).set(c.f2);
  return buf;
}
function unpackCoeffs(buf) {
  const dv = new DataView(buf);
  if (dv.getUint32(0, true) !== 0x53424331) throw new Error('Not a Sextant Batch map file.');
  const hlen = dv.getUint32(4, true), head = JSON.parse(new TextDecoder().decode(new Uint8Array(buf, 8, hlen)));
  const pad = (x) => (x + 3) & ~3, n = head.n;
  const off = { h: 8 + pad(hlen) }; off.k = off.h + pad(2 * n); off.l = off.k + pad(2 * n); off.p1 = off.l + pad(2 * n); off.p2 = off.p1 + pad(2 * n); off.f1 = off.p2 + pad(2 * n); off.f2 = off.f1 + 4 * n;
  return Object.assign(head, { h: new Int16Array(buf, off.h, n), k: new Int16Array(buf, off.k, n), l: new Int16Array(buf, off.l, n), p1: new Uint16Array(buf, off.p1, n), p2: new Uint16Array(buf, off.p2, n), f1: new Float32Array(buf, off.f1, n), f2: new Float32Array(buf, off.f2, n) });
}
/* FFT of the coefficients into two periodic maps */
function mapsFromCoeffs(c, maxPoints) {
  const deg = (p) => { const a = new Float32Array(p.length); for (let i = 0; i < p.length; i++) a[i] = p[i] / 65535 * 360; return a; };
  const base = { h: Int32Array.from(c.h), k: Int32Array.from(c.k), l: Int32Array.from(c.l), cell: c.cell, symops: c.ops, dmin: Math.max(0.9, c.dmin || 2), rate: 3, maxPoints: maxPoints || 24e6 };
  const a = DVFFT.synthesize(Object.assign({}, base, { F: c.f1, phi: deg(c.p1) }));
  const b = DVFFT.synthesize(Object.assign({}, base, { F: c.f2, phi: deg(c.p2) }));
  return { N: a.N, m2: a.data, md: b.data, cell: c.cell, ops: c.ops };
}

// ------------------------------------------------------------------ models
function recordsOf(store, skip) {
  const out = [];
  for (let i = 0; i < store.n; i++) {
    if (skip && skip(i)) continue;
    const a = store.atoms[i];
    out.push(Object.assign({}, a, { x: store.xyz[3 * i], y: store.xyz[3 * i + 1], z: store.xyz[3 * i + 2], occ: store.occ[i], b: RF.bIso(store.U, i), aniso: store.aniso[i] ? Array.from(store.U.subarray(6 * i, 6 * i + 6)) : null }));
  }
  return out;
}
function nextChainId(recs, also) {
  const used = new Set(recs.map((r) => r.chain).concat(also || []));
  for (const c of 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789') if (!used.has(c)) return c;
  return 'Z';
}
const atomKey = (a) => a.chain + '|' + a.resSeq + '|' + (a.iCode || ' ') + '|' + a.resName + '|' + a.name + '|' + (a.altLoc || ' ');
/* pdbText + chosen poses -> new pdbText (displaced waters removed, each pose as its own chain) */
function mergePoses(pdbText, poses, cellParams, spg) {
  const store = RF.buildStore(RF.parseModel(pdbText), { log: () => {} });
  const rm = new Set();
  for (const p of poses) for (const w of p.removeKeys || []) rm.add(w);
  // waters closer than 2.2 Å to any ligand atom also go (poses edited in the viewer have no list)
  const ligAtoms = poses.flatMap((p) => p.xyz);
  for (let i = 0; i < store.n; i++) {
    const a = store.atoms[i]; if (!WATERS.has(a.resName)) continue;
    const x = store.xyz[3 * i], y = store.xyz[3 * i + 1], z = store.xyz[3 * i + 2];
    if (ligAtoms.some((q) => (q[0] - x) ** 2 + (q[1] - y) ** 2 + (q[2] - z) ** 2 < 4.84)) rm.add(atomKey(a));
  }
  const recs = recordsOf(store, (i) => rm.has(atomKey(store.atoms[i])));
  const removed = store.n - recs.length;
  const chains = [];
  for (const p of poses) {
    const ch = nextChainId(recs, chains); chains.push(ch);
    recs.push(...RF.ligandAtomRecords({ code: p.code, names: p.names, els: p.els }, Float64Array.from(p.xyz.flat()), ch, 1, Math.round(10 * (p.bEstimate || 30)) / 10));
  }
  const st2 = RF.buildStore({ atoms: recs, cryst: null, header: [] }, { log: () => {} });
  return { pdb: RF.writePDB(st2, MR.makeCell(cellParams), spg, ['MODEL FROM SEXTANT BATCH ' + BT.VERSION + ' (GNU AGPL-3.0)']), removedWaters: removed, chains };
}
/* remove residues (ligands) from a model */
function removeResidues(pdbText, keys, cellParams, spg) {
  const store = RF.buildStore(RF.parseModel(pdbText), { log: () => {} });
  const ks = new Set(keys);
  const recs = recordsOf(store, (i) => { const a = store.atoms[i]; return ks.has(a.chain + '|' + a.resSeq + '|' + a.resName); });
  const st2 = RF.buildStore({ atoms: recs, cryst: null, header: [] }, { log: () => {} });
  return RF.writePDB(st2, MR.makeCell(cellParams), spg, ['MODEL FROM SEXTANT BATCH ' + BT.VERSION + ' (GNU AGPL-3.0)']);
}

// ------------------------------------------------------------------ comparison with the data set's own model
function fracOf(cell, p) { return MR.M3.vec(cell.M, p); }
function cartOf(cell, f) { return MR.M3.vec(cell.O, f); }
function applyOp(op, f) { const R = op.R; return [R[0] * f[0] + R[1] * f[1] + R[2] * f[2] + op.t[0], R[3] * f[0] + R[4] * f[1] + R[5] * f[2] + op.t[1], R[6] * f[0] + R[7] * f[1] + R[8] * f[2] + op.t[2]]; }
const ALLOWED = [0, 1 / 4, 1 / 3, 1 / 2, 2 / 3, 3 / 4];
/* find symmetry operator + allowed origin shift that put the placed protein on the reference protein.
 * placedCA/refCA: [{resSeq,resName,p}] (all chains). Returns {op, shift, rmsd, n} or null. */
function frameMatch(placedCA, refCA, cellParams, ops) {
  if (!placedCA.length || !refCA.length) return null;
  const cell = MR.makeCell(cellParams);
  // polar axes: every rotation keeps the axis
  const polar = [0, 1, 2].map((i) => ops.every((o) => Math.abs(o.R[i * 3 + i] - 1) < 1e-6 && Math.abs(o.R[((i + 1) % 3) * 3 + i]) < 1e-6 && Math.abs(o.R[((i + 2) % 3) * 3 + i]) < 1e-6));
  const byChain = (list) => { const m = new Map(); for (const a of list) { if (!m.has(a.chain)) m.set(a.chain, []); m.get(a.chain).push(a); } return m; };
  const P = byChain(placedCA), Rf = byChain(refCA);
  let best = null;
  for (const [, pc] of P) for (const [, rc] of Rf) {
    const rmap = new Map(rc.map((a) => [a.resSeq + a.resName, a.p]));
    const pairs = pc.filter((a) => rmap.has(a.resSeq + a.resName)).map((a) => [a.p, rmap.get(a.resSeq + a.resName)]);
    if (pairs.length < 15) continue;
    const fr = pairs.map(([p]) => fracOf(cell, p)), fq = pairs.map(([, q]) => fracOf(cell, q));
    for (const op of ops) {
      const g = fr.map((f) => applyOp(op, f));
      const d = [0, 1, 2].map((r) => fq.reduce((s, f, i) => s + f[r] - g[i][r], 0) / g.length);
      const shift = d.map((v, r) => {
        if (polar[r]) return v;
        const base = Math.floor(v); let b = base, bd = Infinity;
        for (const a of ALLOWED.concat([1])) { const c = base + a; if (Math.abs(c - v) < bd) { bd = Math.abs(c - v); b = c; } }
        return b;
      });
      let s = 0;
      for (let i = 0; i < g.length; i++) { const c = cartOf(cell, [g[i][0] + shift[0], g[i][1] + shift[1], g[i][2] + shift[2]]), q = pairs[i][1]; s += (c[0] - q[0]) ** 2 + (c[1] - q[1]) ** 2 + (c[2] - q[2]) ** 2; }
      const rmsd = Math.sqrt(s / g.length);
      if (!best || rmsd < best.rmsd) best = { op, shift, rmsd, n: g.length };
    }
  }
  return best && best.rmsd < 3.0 ? best : (best ? Object.assign(best, { failed: true }) : null);
}
/* ligand RMSD (matched by atom name) to the closest copy of the same ligand in the reference model, using the frame match and symmetry */
function ligandToRef(lig, ref, frame, cellParams, ops) {
  const cands = (ref && ref.ligands || []).filter((l) => l.code === lig.code);
  if (!cands.length) return null;
  const cell = MR.makeCell(cellParams);
  const tx = (p) => { if (!frame || frame.failed) return fracOf(cell, p); const g = applyOp(frame.op, fracOf(cell, p)); return [g[0] + frame.shift[0], g[1] + frame.shift[1], g[2] + frame.shift[2]]; };
  const mine = lig.atoms.map((a) => ({ name: a.name, f: tx(a.p) }));
  let best = Infinity;
  for (const rl of cands) {
    const rm = new Map(rl.atoms.map((a) => [a.name, fracOf(cell, a.p)]));
    const pairs = mine.filter((a) => rm.has(a.name)).map((a) => [a.f, rm.get(a.name)]);
    if (pairs.length < Math.max(3, 0.6 * mine.length)) continue;
    for (const op of ops) {
      const g = pairs.map(([, q]) => applyOp(op, q));
      // lattice translation that brings the centroid closest
      const d = [0, 1, 2].map((r) => Math.round(pairs.reduce((s, [f], i) => s + f[r] - g[i][r], 0) / g.length));
      let s = 0;
      for (let i = 0; i < g.length; i++) { const a = cartOf(cell, pairs[i][0]), b = cartOf(cell, [g[i][0] + d[0], g[i][1] + d[1], g[i][2] + d[2]]); s += (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2; }
      best = Math.min(best, Math.sqrt(s / g.length));
    }
  }
  return isFinite(best) ? best : null;
}
function caOf(pdbText) {
  const out = [];
  for (const l of pdbText.split('\n')) if (l.startsWith('ATOM  ') && l.slice(12, 16).trim() === 'CA' && (l[16] === ' ' || l[16] === 'A')) out.push({ chain: l[21], resSeq: parseInt(l.slice(22, 26), 10), resName: l.slice(17, 20).trim(), p: [+l.slice(30, 38), +l.slice(38, 46), +l.slice(46, 54)] });
  return out;
}

// ------------------------------------------------------------------ ligand metrics in the final maps
function ligandMetrics(pdbText, maps, dmin, codes) {
  const g2 = RF._gridOf({ data: maps.m2, N: maps.N, cell: maps.cell }), gd = RF._gridOf({ data: maps.md, N: maps.N, cell: maps.cell });
  const res = new Map();
  for (const l of pdbText.split('\n')) {
    if (!l.startsWith('HETATM')) continue;
    const resName = l.slice(17, 20).trim(); if (WATERS.has(resName) || (codes && !codes.includes(resName))) continue;
    const key = l[21] + '|' + parseInt(l.slice(22, 26), 10) + '|' + resName;
    if (!res.has(key)) res.set(key, { key, code: resName, chain: l[21], resSeq: parseInt(l.slice(22, 26), 10), atoms: [] });
    res.get(key).atoms.push({ name: l.slice(12, 16).trim(), p: [+l.slice(30, 38), +l.slice(38, 46), +l.slice(46, 54)], b: +l.slice(60, 66), el: (l.slice(76, 78).trim() || l.slice(12, 14).trim()).toUpperCase() });
  }
  const out = [];
  for (const r of res.values()) {
    const P = r.atoms.map((a) => a.p), els = r.atoms.map((a) => a.el);
    let rho = 0, cov = 0, dmax = -Infinity, dminv = Infinity;
    for (const p of P) { const v = g2.sampler.sample(p[0], p[1], p[2], null); rho += v; if (v >= 1) cov++; const dv = gd.sampler.sample(p[0], p[1], p[2], null); dmax = Math.max(dmax, dv); dminv = Math.min(dminv, dv); }
    const rscc = RF._rsccOf(P, els, g2.sampler, g2, dmin);
    out.push({ key: r.key, code: r.code, chain: r.chain, resSeq: r.resSeq, nAtoms: P.length, rscc, meanRho: rho / P.length, coverage: cov / P.length, diffMax: dmax, diffMin: dminv, bMean: r.atoms.reduce((s, a) => s + a.b, 0) / P.length, centre: [0, 1, 2].map((q) => P.reduce((s, p) => s + p[q], 0) / P.length), atoms: r.atoms });
  }
  return out;
}

// ------------------------------------------------------------------ one refinement run, with maps and compact coefficients
async function refineOnce(inp, opts, post, label, f0, f1) {
  const ui = {
    log: (m) => post({ type: 'log', m: '  ' + m }),
    stage: (s, f) => post({ type: 'progress', s: label + ' · ' + s, f: f0 + (f1 - f0) * (f || 0) }),
    cycle: () => {},
  };
  const out = await RF.refine(inp, opts, ui);
  const coeffs = compactCoeffs(out.mtzBuffer, out.mtzAdded, out.data.dmin);
  const maps = mapsFromCoeffs(coeffs);
  return { out, coeffs, maps };
}
function refSummary(out) {
  const d = out.data, f = out.final, s = out.start;
  return {
    rwork: f.rwork, rfree: f.rfree, rwork0: s ? s.rwork : null, rfree0: s ? s.rfree : null, bond: f.bond, angle: f.angle, bmean: f.bmean,
    nWater: out.store ? out.store.atoms.filter((a) => WATERS.has(a.resName)).length : null,
    rama: out.rama ? { favoured: out.rama.n ? out.rama.core / out.rama.n : null, outliers: out.rama.outlier } : null,
    dmin: d.dmin, dmax: d.dmax, nWork: d.nWork, nFree: d.nFree, freeGenerated: d.freeGenerated, obs: d.choice.label, adp: out.adpDecision ? out.adpDecision.mode : null,
    meanFOM: out.coeffs ? out.coeffs.meanFOM : null, elapsed: out.elapsed,
  };
}

// ------------------------------------------------------------------ the job
/* d: {step: 'mr'|'ligand'|'refine', name, mtzBuf, searchPdb, depPdb, dicts:[{name,text}], mrPdb, modelText, dev, opts}
 * post({type: 'log'|'progress'|'done'|'error', ...}) */

/* Rigid-body MR for isomorphous data (same space group, cell within isoTol): the search model is already about in place,
 * so instead of a search each protein chain is one rigid body, refined (rotation + translation, 6 parameters) against the
 * data by maximising the correlation with the observed intensities, the other chains held fixed; two resolution stages
 * (to 4 Å, then to 3 Å or the data limit). The atoms of the search model are moved by each chain's transform, so names,
 * numbering and B-factors stay as they were. */
async function rigidBodyMR(pdbText, mtz, cellParams, spg, o, dev, log, post) {
  const choice = pickObs(mtz, 'I'), data = MR.mtzToData(mtz, choice), cell = MR.makeCell(cellParams);
  const all = MR.prepareModel(MR.parseCoordinates(pdbText), { polyAla: false, plddtCut: null, chains: null });
  const ids = MR.modelChains(all);
  const bodies = [];
  for (const id of ids) {
    try { const m = MR.prepareModel(MR.parseCoordinates(pdbText), { polyAla: false, plddtCut: null, chains: [id] }); if (m.natoms >= 20) bodies.push({ id, model: m, pose: { q: [1, 0, 0, 0], t: MR.M3.vec(cell.M, m.center) } }); } catch (e) { /* too small to be a body */ }
  }
  if (!bodies.length) bodies.push({ id: ids.join(''), model: all, pose: { q: [1, 0, 0, 0], t: MR.M3.vec(cell.M, all.center) } });
  let B = null;
  if (dev === 'gpu') { try { B = await MR.createGPUBackend(() => {}); } catch (e) { log('  WebGPU failed to start (' + e.message + '); rigid body on the CPU.'); } }
  if (!B) B = MR.CPUBackend;
  let s2 = 0; const MT = MR.M3.T(cell.M);
  for (let r = 0; r < data.n; r++) { const q = MR.M3.vec(MT, [data.hkl[3 * r], data.hkl[3 * r + 1], data.hkl[3 * r + 2]]); s2 = Math.max(s2, q[0] * q[0] + q[1] * q[1] + q[2] * q[2]); }
  const dminData = 1 / Math.sqrt(s2);
  const rms = MR.chothiaLeskRms((o.identity || 95) / 100);
  const stages = [Math.max(dminData, 4.0), Math.max(dminData, 3.0), Math.max(dminData, 2.5)].filter((v, i, a) => i === 0 || v < a[i - 1] - 0.05);
  const isCPU = B.name === 'CPU';
  const total = async (refl) => { const F = new Float32Array(2 * refl.nr); for (const b of bodies) { const f = await MR.fixedF(B, b.model, refl, [b.pose]); for (let i = 0; i < F.length; i++) F[i] += f[i]; } return F; };
  let cc0 = null, cc = null, refl = null, ccStart = null;
  const start = bodies.map((b) => ({ q: b.pose.q.slice(), t: b.pose.t.slice() }));
  for (let si = 0; si < stages.length; si++) {
    refl = MR.prepareReflections(data, { dlow: Math.max(o.dlow || 10, 12), dhigh: stages[si], rms, maxRefl: isCPU ? 2500 : 0 });
    const nCyc = isCPU ? 1 : 2;
    for (let cyc = 0; cyc < nCyc; cyc++) {
      for (let bi = 0; bi < bodies.length; bi++) {
        post({ type: 'progress', s: `MR · rigid body ${stages[si].toFixed(1)} Å · chain ${bodies[bi].id}`, f: 0.1 + 0.7 * (si * nCyc * bodies.length + cyc * bodies.length + bi) / (stages.length * nCyc * bodies.length) });
        const others = bodies.filter((_, j) => j !== bi);
        let ff = null;
        if (others.length) { ff = new Float32Array(2 * refl.nr); for (const b of others) { const f = await MR.fixedF(B, b.model, refl, [b.pose]); for (let i = 0; i < ff.length; i++) ff[i] += f[i]; } }
        const r = await MR.refinePose(B, bodies[bi].model, refl, bodies[bi].pose, ff, cell, { ang0: si ? 0.4 : 1.0, dt0: si ? 0.12 : 0.3, maxIter: isCPU ? 15 : 60 });
        bodies[bi].pose = r.pose;
      }
    }
    cc = MR.ccOfF(await total(refl), refl);
    log(`  rigid body to ${stages[si].toFixed(2)} Å (${refl.nr} reflections): CC ${cc.toFixed(3)}.`);
  }
  // the starting model scored on the same (last) set of reflections, so the two numbers compare
  const now = bodies.map((b) => b.pose); bodies.forEach((b, i) => { b.pose = start[i]; });
  cc0 = MR.ccOfF(await total(refl), refl); bodies.forEach((b, i) => { b.pose = now[i]; });
  if (B.destroy && B !== MR.CPUBackend) try { B.destroy(); } catch (e) { /* ignore */ }
  // move the original atoms: x' = R·(x − c) + O·t
  const xf = new Map(), moves = [];
  for (const b of bodies) {
    const R = MR.quatToMat(b.pose.q), T = MR.M3.vec(cell.O, b.pose.t), c = b.model.center;
    const f = (p) => { const v = MR.M3.vec(R, [p[0] - c[0], p[1] - c[1], p[2] - c[2]]); return [v[0] + T[0], v[1] + T[1], v[2] + T[2]]; };
    const ang = 2 * Math.acos(Math.min(1, Math.abs(b.pose.q[0]))) * 180 / Math.PI, d = f(c);
    moves.push({ chain: b.id, rot: ang, shift: Math.hypot(d[0] - c[0], d[1] - c[1], d[2] - c[2]) });
    for (const ch of String(b.id)) xf.set(ch, f);
  }
  const lines = pdbText.split('\n').map((l) => {
    if (!/^(ATOM  |HETATM)/.test(l)) return l;
    const f = xf.get(l[21]); if (!f) return l;
    const p = f([+l.slice(30, 38), +l.slice(38, 46), +l.slice(46, 54)]);
    return l.slice(0, 30) + p.map((v) => v.toFixed(3).padStart(8)).join('') + l.slice(54);
  });
  return { pdbLines: lines, cc0, cc, moves, dhigh: stages[stages.length - 1], dmin: dminData, obs: choice.label, backend: B.name };
}

async function job(d, post) {
  const T0 = Date.now();
  const o = Object.assign({ identity: 90, dlow: 10, dhighMin: 4, skipIso: true, isoTol: 0.02, copies: 0, cyclesFirst: 4, cyclesLigand: 3, cyclesRefine: 4, waters: true, watersStep2: false, minScore: 30, maxLigands: 0, adpMode: 'auto', tls: 'off', ncs: true }, d.opts || {});
  const log = (m) => post({ type: 'log', m });
  const result = { step: d.step, name: d.name, version: BT.VERSION };
  try {
    // the space group MR chose (an alternative of the same point group, e.g. the enantiomorph) replaces the file's
    // header for every later step; the reflections are unchanged
    let mtzBuf = d.mtzBuf;
    if (d.mrSg && d.step !== 'mr' && MR.mtzBufferWithSpaceGroup) { mtzBuf = MR.mtzBufferWithSpaceGroup(mtzBuf, d.mrSg); log(`Space group ${d.mrSg.name} (chosen by MR; the data file says ${d.mrSg.from}).`); }
    const mtz = MR.parseMTZ(mtzBuf);
    const cellParams = Array.from(mtz.cell), spg = mtz.spgName || 'P 1';
    const codes = dictCodes(d.dicts);
    const dep = d.depPdb ? depositedInfo(d.depPdb, null) : null;
    result.data = { cell: cellParams, spg, nref: mtz.nref };
    result.codes = codes;
    if (dep) result.dep = { rwork: dep.rwork, rfree: dep.rfree, dmin: dep.dmin, program: dep.program, ligands: dep.ligands.filter((l) => codes.includes(l.code)).length };
    let gpuDevice = null;
    if (d.dev === 'gpu' && RF.requestGPU && d.step !== 'mr') { try { gpuDevice = await RF.requestGPU(); } catch (e) { gpuDevice = null; } }
    const refOpts = (cycles, quick) => ({ obs: pickObs(mtz, 'F'), cycles, waters: quick ? false : o.waters, adpMode: quick ? 'iso' : o.adpMode, tls: o.tls, ncs: o.ncs, backend: gpuDevice ? 'gpu' : 'cpu', gpuDevice, keepBackend: true, keepInputWaters: true, dmin: o.refDmin || undefined });
    const userLib = userLibOf(d.dicts, log);

    // ---------------- step 1: MR
    if (d.step === 'mr') {
      // isomorphous data (same space group, cell within isoTol): the search model is already in place; no search needed
      const sc = crystOf(d.searchPdb || '');
      const norm = (g) => String(g || '').replace(/\s+/g, '').toUpperCase();
      if (o.skipIso && sc && norm(sc.spg) === norm(spg) && [0, 1, 2].every((i) => Math.abs(sc.cell[i] - cellParams[i]) / cellParams[i] <= o.isoTol) && [3, 4, 5].every((i) => Math.abs(sc.cell[i] - cellParams[i]) <= 1.5)) {
        const devs = [0, 1, 2].map((i) => (100 * (sc.cell[i] - cellParams[i]) / cellParams[i]).toFixed(1) + '%');
        log(`Isomorphous with the search model (${spg}; cell differences ${devs.join(', ')}): no search; each chain is refined as a rigid body against the data.`);
        let keep = proteinOnly(d.searchPdb).split('\n').filter((l) => !/^(CRYST1|SCALE)/.test(l));
        let rigid = null;
        try {
          rigid = await rigidBodyMR(keep.join('\n'), mtz, cellParams, spg, o, d.dev, log, post);
          keep = rigid.pdbLines;
          log(`Rigid body: CC ${rigid.cc0.toFixed(3)} → ${rigid.cc.toFixed(3)} (${rigid.obs}, to ${rigid.dhigh.toFixed(2)} Å, ${rigid.backend}); ` + rigid.moves.map((m) => `chain ${m.chain} ${m.rot.toFixed(2)}°, ${m.shift.toFixed(2)} Å`).join('; ') + '.');
        } catch (e) { log('Rigid-body refinement failed (' + e.message + '); the model is used in place.'); }
        const nHet = (d.searchPdb.match(/^HETATM/gm) || []).length - (d.searchPdb.match(/^HETATM.{11}MSE/gm) || []).length;
        if (nHet) log(`The search model's ligands, waters and ions (${nHet} atoms) are left out: the model starts as protein only.`);
        const p = cellParams;
        const cryst = 'CRYST1' + p[0].toFixed(3).padStart(9) + p[1].toFixed(3).padStart(9) + p[2].toFixed(3).padStart(9) + p[3].toFixed(2).padStart(7) + p[4].toFixed(2).padStart(7) + p[5].toFixed(2).padStart(7) + ' ' + spg.padEnd(11) + '   1';
        const pdb = [cryst].concat(keep).join('\n');
        result.mr = { pdb, ccFinal: rigid ? rigid.cc : null, cc0: rigid ? rigid.cc0 : null, rigid: rigid ? { moves: rigid.moves, cc0: rigid.cc0, cc: rigid.cc, dhigh: rigid.dhigh } : null, copies: o.copies > 0 ? o.copies : 1, isomorphous: true, dmin: rigid ? rigid.dmin : null, dhigh: rigid ? rigid.dhigh : null, obs: rigid ? rigid.obs : null, time: (Date.now() - T0) / 1000, backend: rigid ? rigid.backend : 'none', solutions: [] };
        if (dep && dep.ca.length) { const fm = frameMatch(caOf(pdb), dep.ca, cellParams, mtz.symops); if (fm) result.mr.vsDep = { rmsd: fm.rmsd, n: fm.n, ok: !fm.failed }; }
        post({ type: 'progress', s: 'MR · maps of the placed model', f: 0.9 });
        const cb = await mrMaps(mtz, pdb, d.dev, null, log);
        result.elapsed = (Date.now() - T0) / 1000;
        post({ type: 'done', result, coeffs: cb }, cb ? [cb] : []);
        return;
      }
      const choice = pickObs(mtz, 'I');
      const data = MR.mtzToData(mtz, choice);
      const model = MR.prepareModel(MR.parseCoordinates(d.searchPdb), { polyAla: false, plddtCut: null, chains: null });
      let B = null;
      if (d.dev === 'gpu') { try { B = await MR.createGPUBackend((m) => log(m)); } catch (err) { log('WebGPU failed to start (' + err.message + '); using the CPU.'); } }
      if (!B) B = MR.CPUBackend;
      // resolution: the data limit, but not finer than dhighMin for the search
      let s2 = 0; const cell = MR.makeCell(cellParams), MT = MR.M3.T(cell.M);
      for (let r = 0; r < data.n; r++) { const q = MR.M3.vec(MT, [data.hkl[3 * r], data.hkl[3 * r + 1], data.hkl[3 * r + 2]]); s2 = Math.max(s2, q[0] * q[0] + q[1] * q[1] + q[2] * q[2]); }
      const dminData = 1 / Math.sqrt(s2);
      const dhigh = Math.max(dminData, o.dhighMin);
      const mt = MR.matthews(cell, mtz.symops.length, model.mass);
      const likely = mt.reduce((b, r) => (Math.abs(r.vm - 2.4) < Math.abs(b.vm - 2.4) ? r : b), mt[0]);
      const copies = o.copies > 0 ? o.copies : likely.n;
      log(`Molecular replacement: ${choice.label}${choice.sigLabel ? '/' + choice.sigLabel : ''}, ${o.dlow}–${dhigh.toFixed(2)} Å (data to ${dminData.toFixed(2)} Å), ${copies} cop${copies > 1 ? 'ies' : 'y'} (Vm ${likely.vm.toFixed(2)}), identity ${o.identity}%.`);
      const res = await MR.runMR(data, model, { dlow: o.dlow, dhigh, identity: o.identity, copies, verbose: false, sgAlternatives: o.sgAlt !== false }, B, {
        log: (m) => log('  ' + m), stage: (s) => post({ type: 'progress', s: 'MR · ' + s }), progress: (f) => post({ type: 'progress', f: 0.98 * f }),
      });
      if (B.destroy && B !== MR.CPUBackend) try { B.destroy(); } catch (e) { /* ignore */ }
      if (res.solutions.length < copies) log(`MR placed ${res.solutions.length} of the ${copies} copies asked: no packing-compatible position for the next one, so the asymmetric unit most likely holds ${res.solutions.length}.`);
      result.mr = {
        pdb: res.pdb, ccFinal: res.ccFinal, copies: res.solutions.length, copiesAsked: copies, stoppedAt: res.stoppedAt == null ? null : res.stoppedAt, matthews: { n: likely.n, vm: likely.vm, solvent: likely.solvent }, dmin: dminData, dhigh, obs: choice.label, time: res.time, backend: B.name,
        solutions: res.solutions.map((s) => ({ copy: s.copy, rfz: s.rfz, tfz: s.tfz, cc: s.cc, clash: s.clash, verdict: s.verdict ? { label: s.verdict.label, level: s.verdict.level } : null })),
        sg: res.sg ? { name: res.sg.name, number: res.sg.number, ops: res.sg.ops, from: res.sg.from } : null,
        sgTests: res.sgTests || null,
      };
      const mtzMR = res.sg ? MR.mtzWithSpaceGroup(mtz, res.sg) : mtz;
      if (res.sg) { result.data.spg = res.sg.name; log(`MR chose ${res.sg.name} instead of ${res.sg.from}: steps 2 and 3 use it.`); }
      if (dep && dep.ca.length) {
        const fm = frameMatch(caOf(res.pdb), dep.ca, cellParams, mtzMR.symops);
        if (fm) result.mr.vsDep = { rmsd: fm.rmsd, n: fm.n, ok: !fm.failed };
      }
      post({ type: 'progress', s: 'MR · maps of the placed model', f: 0.99 });
      const cb = await mrMaps(mtzMR, res.pdb, d.dev, dminData, log);
      result.elapsed = (Date.now() - T0) / 1000;
      post({ type: 'done', result, coeffs: cb }, cb ? [cb] : []);
      return;
    }

    // ---------------- step 2: refine MR model, find and fit ligands, refine with them
    let modelText, mapsNow, outNow, coeffsNow;
    if (d.step === 'ligand') {
      // Step 2: the protein alone is refined and its maps are searched for the ligand. The poses found are NOT put in the
      // model: they stay as a separate set of candidates, so the phases (and the maps used to judge them) carry no ligand bias.
      if (!d.mrPdb) throw new Error('Run molecular replacement first.');
      d.mrPdb = proteinOnly(d.mrPdb);
      const w2 = !!o.watersStep2;
      log(`Refinement of the protein (${o.cyclesFirst} macrocycles, ${w2 ? 'with waters' : 'no waters, so none sit in a ligand site'}). The ligand is not in the model: the maps are unbiased for judging it.`);
      const r1 = await refineOnce({ mtz, modelText: d.mrPdb, modelName: d.name + '_mr.pdb', userLib }, Object.assign(refOpts(o.cyclesFirst), { waters: w2 }), post, 'Refine', 0, 0.8);
      result.refine1 = refSummary(r1.out);
      log(`  R-work ${(100 * r1.out.final.rwork).toFixed(2)}%, R-free ${(100 * r1.out.final.rfree).toFixed(2)}%.`);
      modelText = r1.out.pdbText; mapsNow = r1.maps; outNow = r1.out; coeffsNow = r1.coeffs;
      const lig = { searched: codes.slice(), candidates: [], log: [] };
      result.ligand = lig;
      if (!codes.length) log('No ligand restraint dictionary (CIF) in this data set; ligand search skipped.');
      else {
        post({ type: 'progress', s: 'Ligand search · ' + codes.join(', '), f: 0.82 });
        const store = RF.buildStore(RF.parseModel(modelText), { log: () => {} });
        const coords = {};
        for (const t of d.dicts || []) { try { Object.assign(coords, RF.cifLigandCoords(t.text)); } catch (e) { /* ignore */ } }
        const ligands = codes.map((code) => ({ code, entry: userLib[code], coords: coords[code] })).filter((l) => l.entry);
        const keys = store.atoms.map(atomKey);
        const sr = RF.ligandSearch({ store, map2: { data: mapsNow.m2, N: mapsNow.N, cell: mapsNow.cell }, mapd: { data: mapsNow.md, N: mapsNow.N, cell: mapsNow.cell }, ops: mapsNow.ops, dmin: outNow.data.dmin, ligands, opts: {} },
          (f, s) => post({ type: 'progress', s: 'Ligand search · ' + s, f: 0.82 + 0.15 * f }));
        lig.log = sr.log;
        for (const l of sr.log) log('  ' + l);
        lig.sites = sr.sites.map((s) => ({ id: s.id, centroid: s.centroid, vol: s.vol, meanRho: s.meanRho, maxDiff: s.maxDiff }));
        const kept0 = sr.candidates.filter((c) => c.score >= o.minScore).map((c) => Object.assign({}, c, { removeKeys: c.removeWaters.map((i) => keys[i]) }));
        const rel = relocateToAsu(kept0, modelText, cellParams, mtz.symops);
        if (rel.moved) log(`  ${rel.moved} pose${rel.moved > 1 ? 's were' : ' was'} moved to the symmetry copy that touches the model's asymmetric unit.`);
        const kept = symDedupe(rel.cands, cellParams, mtz.symops);
        if (kept.length < kept0.length) log(`  ${kept0.length - kept.length} pose${kept0.length - kept.length > 1 ? 's were' : ' was'} a symmetry copy of a better pose and left out.`);
        lig.candidates = kept.slice(0, 12).map((c) => ({ rank: c.rank, code: c.code, site: c.site, siteVol: c.siteVol, score: c.score, verdict: c.verdict, rscc: c.rscc, coverage: c.coverage, explained: c.explained, severe: c.severe, hbonds: c.hbonds, meanRho: c.meanRho, meanDiff: c.meanDiff, xyz: c.xyz, names: c.names, els: c.els, bEstimate: c.bEstimate, removeKeys: c.removeKeys, contacts: c.contacts, movedBySymmetry: !!c.movedBySymmetry, state: 'pending' }));
        log(lig.candidates.length ? `${lig.candidates.length} candidate pose${lig.candidates.length > 1 ? 's' : ''} kept for review (score ≥ ${o.minScore}); none is in the model until you accept it.` : `No pose scored ${o.minScore} or more.`);
      }
    } else if (d.step === 'refine') {
      if (!d.modelText) throw new Error('No model to refine.');
      log(`Refinement (${o.cyclesRefine} macrocycles).`);
      const r3 = await refineOnce({ mtz, modelText: d.modelText, modelName: d.name + '.pdb', userLib }, refOpts(o.cyclesRefine), post, 'Refine', 0, 0.97);
      outNow = r3.out; mapsNow = r3.maps; coeffsNow = r3.coeffs;
    } else throw new Error('Unknown step ' + d.step);

    // ---------------- final model: statistics, ligand metrics, comparison
    post({ type: 'progress', s: 'Ligand metrics', f: 0.98 });
    const fin = refSummary(outNow);
    const finalPdb = outNow.pdbText;
    const lm = ligandMetrics(finalPdb, mapsNow, outNow.data.dmin, codes.length ? codes : null);
    let frame = null;
    if (dep && dep.ca.length) { frame = frameMatch(caOf(finalPdb), dep.ca, cellParams, mtz.symops); if (frame) fin.vsDep = { rmsd: frame.rmsd, n: frame.n, ok: !frame.failed }; }
    for (const l of lm) { l.rmsdDep = dep ? ligandToRef(l, dep, frame, cellParams, mtz.symops) : null; delete l.atoms; }
    fin.ligands = lm;
    fin.nWater = (finalPdb.match(/^HETATM.{11}HOH/gm) || []).length;
    fin.table1 = outNow.table1 ? { rows: outNow.table1.rows, outerLabel: outNow.table1.outerLabel } : null;
    fin.spg = spg; fin.cell = cellParams;
    result.final = fin;
    result.pdb = finalPdb;
    result.cif = outNow.cifText;
    const coeffBuf = packCoeffs(coeffsNow);
    result.elapsed = (Date.now() - T0) / 1000;
    log(`Final: R-work ${(100 * fin.rwork).toFixed(2)}%, R-free ${(100 * fin.rfree).toFixed(2)}%; ${lm.length ? lm.map((l) => `${l.code} ${l.chain}${l.resSeq} RSCC ${l.rscc == null ? '—' : l.rscc.toFixed(2)}${l.rmsdDep != null ? ', ' + l.rmsdDep.toFixed(2) + ' Å from the reference' : ''}`).join('; ') : 'no ligand in the model'}. ${result.elapsed.toFixed(0)} s.`);
    if (gpuDevice && gpuDevice.destroy) try { gpuDevice.destroy(); } catch (e) { /* ignore */ }
    post({ type: 'done', result, mtz: outNow.mtzBuffer, coeffs: coeffBuf }, [outNow.mtzBuffer, coeffBuf]);
  } catch (err) {
    post({ type: 'error', message: err && err.message ? err.message : String(err), stack: err && err.stack });
  }
}

/* local ligand fit (viewer): search around a point for one ligand code */
function localFit(d, post) {
  try {
    const store = RF.buildStore(RF.parseModel(d.pdb), { log: () => {} });
    const lib = userLibOf(d.dicts), coords = {};
    for (const t of d.dicts || []) { try { Object.assign(coords, RF.cifLigandCoords(t.text)); } catch (e) { /* ignore */ } }
    const ligands = d.codes.map((code) => ({ code, entry: lib[code] || (RF.LIB || {})[code], coords: coords[code] })).filter((l) => l.entry);
    if (!ligands.length) throw new Error('No restraint dictionary for ' + d.codes.join(', ') + '.');
    const keys = store.atoms.map(atomKey);
    const maps = mapsFromCoeffs(unpackCoeffs(d.coeffs));
    const sr = RF.ligandSearch({ store, map2: { data: maps.m2, N: maps.N, cell: maps.cell }, mapd: { data: maps.md, N: maps.N, cell: maps.cell }, ops: maps.ops, dmin: d.dmin, ligands, opts: d.centre ? { local: { centre: d.centre } } : {} }, (f, s) => post({ type: 'progress', f, s }));
    const rel = relocateToAsu(sr.candidates.map((c) => Object.assign({}, c, { removeKeys: c.removeWaters.map((i) => keys[i]) })), d.pdb, maps.cell, maps.ops);
    const relC = symDedupe(rel.cands, maps.cell, maps.ops);
    post({ type: 'done', res: { log: sr.log, candidates: relC.slice(0, 12).map((c) => ({ rank: c.rank, code: c.code, site: d.centre ? 'local' : c.site, score: c.score, verdict: c.verdict, rscc: c.rscc, coverage: c.coverage, explained: c.explained, severe: c.severe, hbonds: c.hbonds, xyz: c.xyz, names: c.names, els: c.els, bEstimate: c.bEstimate, removeKeys: c.removeKeys, contacts: c.contacts, movedBySymmetry: !!c.movedBySymmetry })) } });
  } catch (err) { post({ type: 'error', message: err && err.message ? err.message : String(err) }); }
}

/* AI ligand search (rounds ≥ 2): the same search as step 2 on the same unbiased maps (protein only in the phases), with
 * the parameters learned from the user's decisions (site level, number of sites, poses kept), plus a local search at each
 * binding site learned in OTHER data sets. All poses come back as candidates with their map statistics; the ranking by
 * the learned model is done on the page. */
function aiSearch(d, post) {
  try {
    const T0 = Date.now(), P = d.params || {};
    const store = RF.buildStore(RF.parseModel(d.pdb), { log: () => {} });
    const lib = userLibOf(d.dicts), coords = {};
    for (const t of d.dicts || []) { try { Object.assign(coords, RF.cifLigandCoords(t.text)); } catch (e) { /* ignore */ } }
    const ligands = d.codes.map((code) => ({ code, entry: lib[code] || (RF.LIB || {})[code], coords: coords[code] })).filter((l) => l.entry);
    if (!ligands.length) throw new Error('No restraint dictionary for ' + d.codes.join(', ') + '.');
    const keys = store.atoms.map(atomKey);
    const maps = mapsFromCoeffs(unpackCoeffs(d.coeffs));
    const inp = { store, map2: { data: maps.m2, N: maps.N, cell: maps.cell }, mapd: { data: maps.md, N: maps.N, cell: maps.cell }, ops: maps.ops, dmin: d.dmin, ligands };
    const centres = d.centres || [], nTot = 1 + centres.length, log = [];
    const all = [];
    const g = RF.ligandSearch(Object.assign({}, inp, { opts: { level: P.level, maxSites: P.maxSites, perSite: P.perSite } }), (f, s) => post({ type: 'progress', f: 0.9 * f / nTot, s: 'AI search · ' + s }));
    log.push(...g.log.map((l) => 'global: ' + l));
    for (const c of g.candidates) all.push(Object.assign(c, { how: 'global' }));
    centres.forEach((ctr, k) => {
      try {
        const loc = RF.ligandSearch(Object.assign({}, inp, { opts: { local: { centre: ctr.p, radius: 8, tether: 4 }, perSite: 3, nRot: P.nRotLocal || 160 } }), (f, s) => post({ type: 'progress', f: 0.9 * (k + 1 + f) / nTot, s: `AI search · learned site ${k + 1}/${centres.length} · ${s}` }));
        log.push(`learned site ${k + 1} (${ctr.label || ''}): ` + (loc.candidates.length ? loc.candidates.slice(0, 2).map((c) => `${c.code} score ${c.score.toFixed(0)}`).join('; ') : 'no pose'));
        for (const c of loc.candidates) all.push(Object.assign(c, { how: 'learned site', siteLabel: ctr.label, site: 'L' + (k + 1) }));
      } catch (e) { log.push(`learned site ${k + 1}: ${e.message}`); }
    });
    const kept0 = all.filter((c) => c.score >= (P.minScore != null ? P.minScore : 20)).map((c) => Object.assign({}, c, { removeKeys: (c.removeWaters || []).map((i) => keys[i]) }));
    const rel = relocateToAsu(kept0, d.pdb, maps.cell, maps.ops);
    const ded = symDedupe(rel.cands.sort((a, b) => b.score - a.score), maps.cell, maps.ops);
    post({ type: 'done', res: { log, elapsed: (Date.now() - T0) / 1000, candidates: ded.slice(0, 30).map((c) => ({ code: c.code, site: c.site, how: c.how, siteLabel: c.siteLabel, siteVol: c.siteVol, score: c.score, verdict: c.verdict, rscc: c.rscc, coverage: c.coverage, explained: c.explained, severe: c.severe, hbonds: c.hbonds, meanRho: c.meanRho, meanDiff: c.meanDiff, xyz: c.xyz, names: c.names, els: c.els, bEstimate: c.bEstimate, removeKeys: c.removeKeys, contacts: c.contacts, movedBySymmetry: !!c.movedBySymmetry })) } });
  } catch (err) { post({ type: 'error', message: err && err.message ? err.message : String(err) }); }
}

function dispatch(d, post) {
  if (d && d.kind === 'localfit') return Promise.resolve(localFit(d, post));
  if (d && d.kind === 'aisearch') return Promise.resolve(aiSearch(d, post));
  return job(d, post);
}

Object.assign(BT, { relocateToAsu, symDedupe, proteinOnly, mrMaps, pickObs, depositedInfo, dictCodes, compactCoeffs, packCoeffs, unpackCoeffs, mapsFromCoeffs, mergePoses, removeResidues, frameMatch, ligandToRef, caOf, ligandMetrics, job, localFit, aiSearch, dispatch, crystOf, WATERS });
if (typeof module !== 'undefined' && module.exports) module.exports = BT;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

self.onmessage = (e) => BT.dispatch(e.data, (m, tr) => self.postMessage(m, tr || []));
