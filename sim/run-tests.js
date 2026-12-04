// Katsepink: iga stsenaarium N korda juhuslike müra- ja algtingimustega (Monte Carlo)
const S = require('./sim-core.js');
const N = +(process.argv[2] || 100);
const VER = +(process.argv[3] || 2); S.P.fn.version = VER;
const out = { N, version: VER, params: S.P, cases: [] };
for (const scn of S.SCN) {
  const runs = [];
  for (let k = 0; k < N; k++) runs.push(S.runScenario(scn, { seed: 1000 + k * 7919, jitter: true }));
  const num = (a) => a.filter(x => x !== null && x !== undefined && isFinite(x));
  const stat = (a) => { a = num(a); if (!a.length) return null; a.sort((x, y) => x - y);
    return { mean: a.reduce((s, x) => s + x, 0) / a.length, min: a[0], max: a[a.length - 1], p05: a[Math.floor(0.05 * (a.length - 1))], p50: a[Math.floor(0.5 * (a.length - 1))] }; };
  const c = {
    id: scn.id, grp: scn.grp, name: scn.name, req: scn.req, expect: scn.expect, ref: !!scn.ref,
    passRate: scn.ref ? null : runs.filter(r => r.pass).length / N,
    collRate: runs.filter(r => r.collision).length / N,
    warnRate: runs.filter(r => r.firstWarn !== null).length / N,
    intervRate: runs.filter(r => r.maxInterv).length / N,
    rctbRate: runs.filter(r => r.rctb).length / N,
    lat: stat(runs.map(r => r.lat)), ttc: stat(runs.map(r => r.ttcAtWarn)), minDist: stat(runs.map(r => r.minDist)),
  };
  out.cases.push(c);
  console.log(c.id.padEnd(5), (c.passRate === null ? ' ref' : (100 * c.passRate).toFixed(0).padStart(3) + '%'),
    'coll', (100 * c.collRate).toFixed(0) + '%', 'warn', (100 * c.warnRate).toFixed(0) + '%',
    'lat', c.lat ? c.lat.mean.toFixed(2) : '-', 'ttc', c.ttc ? c.ttc.mean.toFixed(2) + ' (min ' + c.ttc.min.toFixed(2) + ')' : '-',
    'dmin', c.minDist ? c.minDist.mean.toFixed(2) : '-', '|', scn.name);
}
require('fs').writeFileSync(__dirname + '/../tulemused/results_v' + VER + '.json', JSON.stringify(out, null, 1));
