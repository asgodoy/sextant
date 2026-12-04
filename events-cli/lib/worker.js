// Worker thread: map sampling, Z-maps of a slice of test data sets, ligand fits (the same functions the page runs in Web Workers).
const { parentPort } = require('worker_threads');
const { EV } = require('./core.js');
parentPort.on('message', async (msg) => {
  const { id, job } = msg;
  try {
    if (job.kind === 'sample') {
      const r = EV.sampleDataset(job);
      parentPort.postMessage({ id, ok: true, res: { map: r.map, B: r.B } }, [r.map.buffer]);
    } else if (job.kind === 'zslice') {
      const maps = job.maps.map((sab) => new Float32Array(sab));
      const r = EV.zmapsCPU(maps, job.nPts, job.tests, job.comps, job.K, job.sig, job.trim);
      parentPort.postMessage({ id, ok: true, res: { Z: r.Z, M: r.M } }, r.Z.map((a) => a.buffer).concat(r.M.map((a) => a.buffer)));
    } else if (job.kind === 'fit') {
      parentPort.postMessage({ id, ok: true, res: EV.fitLigand(job) });
    } else throw new Error('unknown job ' + job.kind);
  } catch (e) { parentPort.postMessage({ id, ok: false, error: (e && e.message) || String(e) }); }
});
