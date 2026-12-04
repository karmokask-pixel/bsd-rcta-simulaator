// Lisakatsed graafikute jaoks
const S = require('./sim-core.js');
const fs = require('fs');
const out = {};

// E1: tuvastustõenäosus kauguse funktsioonina (analüütiline radarimudel)
out.pd = { r: [], car: [], moto: [], ped: [], carBlock: [] };
for (let r = 1; r <= 80; r += 0.5) {
  out.pd.r.push(r);
  out.pd.car.push(S.pDetect(S.snrDb(10, r, 0, 0), S.P.radar.pfa));
  out.pd.moto.push(S.pDetect(S.snrDb(1, r, 0, 0), S.P.radar.pfa));
  out.pd.ped.push(S.pDetect(S.snrDb(0.5, r, 0, 0), S.P.radar.pfa));
  out.pd.carBlock.push(S.pDetect(S.snrDb(10, r, 0, 20), S.P.radar.pfa));
}

// E2: läheneva sõiduki hoiatuse aeg ja kaugus erinevatel kiiruste vahedel
S.P.fn.version = 2;
const base = S.SCN.find(s => s.id === 'TC04');
out.cvw = [];
for (const dv of [5, 10, 15, 20, 25, 30, 40, 50]) {
  const scn = Object.assign({}, base, { T: Math.min(75 / (dv * S.kmh) + 4, 70), targets: [{ x: -75, y: S.LANE, vKmh: 80 + dv, jv: 0 }] });
  const ttcs = [], dists = [], trueTtc = [];
  for (let k = 0; k < 40; k++) {
    const sim = new S.Sim(scn, { seed: 500 + k * 131, jitter: true });
    for (let i = 0; i < scn.T / S.P.dt; i++) {
      const r = sim.step();
      if (r.wL) {
        const tg = sim.targets[0], [bx] = S.toBody(sim.ego, tg.x + tg.L / 2, tg.y);
        const gap = (-S.P.ego.L / 2 - S.P.fn.zoneBehind) - bx;  // kaugus tsooni tagapiirini
        dists.push(-bx); trueTtc.push(Math.max(gap, 0) / (dv * S.kmh)); ttcs.push(r.ttc);
        break;
      }
    }
  }
  const m = a => a.reduce((s, x) => s + x, 0) / Math.max(a.length, 1);
  out.cvw.push({ dv, n: ttcs.length, ttcEst: m(ttcs.filter(isFinite)), ttcTrue: m(trueTtc), dist: m(dists), ttcTrueMin: Math.min(...trueTtc) });
}

// E3: varjestatud RCTA (TC13) — kokkupõrke osakaal tagurduskiiruse funktsioonina
const occl = S.SCN.find(s => s.id === 'TC13');
out.occl = [];
for (const v of [1, 2, 3, 4, 5.4, 7]) {
  const rows = { v };
  for (const ver of [1, 2]) {
    S.P.fn.version = ver;
    let coll = 0, warn = 0; const N = 60;
    for (let k = 0; k < N; k++) {
      const scn = Object.assign({}, occl, { T: 12, ego: Object.assign({}, occl.ego, { revKmh: v }) });
      const r = S.runScenario(scn, { seed: 2000 + k * 97, jitter: true });
      if (r.collision) coll++; if (r.firstWarn !== null) warn++;
    }
    rows['coll_v' + ver] = coll / N; rows['warn_v' + ver] = warn / N;
  }
  out.occl.push(rows);
}

// E4: ajajooned (üks realisatsioon)
const pick = (log, keys) => log.map(r => Object.fromEntries(keys.map(k => [k, r[k]])));
S.P.fn.version = 2;
const k8 = S.runScenario(S.SCN.find(s => s.id === 'TC08'), { seed: 1000, jitter: true, keepLog: true });
const k9 = S.runScenario(S.SCN.find(s => s.id === 'TC09'), { seed: 1000, jitter: true, keepLog: true });
out.tl_lc = { on: pick(k8.log, ['t', 'egoY', 'wL', 'interv', 'dist', 'zL']), off: pick(k9.log, ['t', 'egoY', 'wL', 'interv', 'dist', 'zL']) };
const rc = {};
for (const ver of [1, 2]) {
  S.P.fn.version = ver;
  const r = S.runScenario(S.SCN.find(s => s.id === 'TC12'), { seed: 1000 + 3 * 7919, jitter: true, keepLog: true });
  rc['v' + ver] = pick(r.log, ['t', 'egoY', 'egoV', 'rL', 'rctb', 'dist', 'coll']);
}
out.tl_rcta = rc;

fs.writeFileSync(__dirname + '/../tulemused/experiments.json', JSON.stringify(out));
console.log(JSON.stringify(out.cvw, null, 0));
console.log(JSON.stringify(out.occl));
console.log('TC08 coll', k8.collision, 'TC09 coll', k9.collision, 'TC12 v1 coll', rc.v1.some(r => r.coll), 'v2', rc.v2.some(r => r.coll));
