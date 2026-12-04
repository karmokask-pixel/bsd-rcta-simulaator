/*
 * BSD/RCTA hoiatus- ja sekkumissüsteemi simulatsioonimudel
 * Grupitöö: Pimenurga jälgimine ja ristuva liikluse hoiatus- ja sekkumissüsteem
 * (R. Voksepp, A. O. Maasik, K-R. Mändar, K. Kask), TTK TAT439, 2026
 *
 * Mudeli osad: sõiduki kinemaatika, radarianduri mudel (SNR, Swerling-1 tuvastus,
 * mõõtemüra, varjestus, blokeering), objektide jälgimine (Kalmani filter + M/N kinnitus),
 * funktsiooniloogika (tsoonid, TTC, olekumasin), sekkumine (rool/ESP, RCTB) ja diagnostika.
 * Sama fail töötab brauseris (interaktiivne leht) ja Node.js-is (katsepink).
 */
(function (root) {
  'use strict';

  // ------------------------------------------------------------------ parameetrid
  const P = {
    dt: 0.05,                 // s, radari tsükkel 20 Hz = simulatsiooni samm
    ego: { L: 4.7, W: 1.85 },
    radar: {
      mountX: -4.7 / 2 + 0.15, mountY: 1.85 / 2 - 0.1,
      boresightDeg: 135,      // vasak radar 135°, parem -135° (kehateljestikus)
      fovDeg: 75,             // ± vaateväli
      rMin: 0.3, rMax: 80,    // m
      snr0: 76.8,             // dB, SNR 1 m kaugusel 1 m² objektilt
      pfa: 1e-6,              // valehäire tõenäosus raku kohta
      thrDb: 13,              // CFAR-lävi (info)
      sigR: 0.15, sigAzDeg: 1.5, sigV: 0.1,
      ghostRate: 0.05,        // valetuvastusi tsükli kohta (keskmine)
    },
    trk: { gate: 3.0, confirmM: 3, confirmN: 5, delTent: 3, delConf: 6, delSide: 20, q: 2.0 },
    fn: {
      vBsdOnKmh: 12, vBsdOffKmh: 10,
      zoneBehind: 3.0,        // m tagumisest kaitserauast taha
      zoneFrontX: 0.9,        // m (juhi silmade / peegli kõrgus kehateljestikus)
      zoneLatMin: 0.5, zoneLatMax: 3.0, // m sõiduki küljest
      cvwTtc: 3.5, cvwRange: 70, cvwLatMax: 4.5,
      overtakeSuppress: -1.5, // m/s, möödasõidetava objekti allasurumine
      statSuppress: 2.0,      // m/s, paigalolevate objektide eristamine
      lcIntentVy: 0.3,        // m/s, rajavahetuse kavatsus külgkiiruse järgi
      intervVmin: 60, intervVmax: 140, // km/h sekkumise kiirusvahemik
      intervAyMax: 3.0, intervDur: 2.5,
      rctaVmaxKmh: 10, rctaTtc: 3.0, rctaVtMin: 1.0, rctaLatRange: 30, rctaBehind: 8,
      rctbTtc: 1.2, rctbDecel: 6.0, rctbHold: 2.0, rctaTtcV2: 3.5, rctbMargin: 0.5, brakeLatency: 0.2,
      blockThrDb: 10, blockTime: 1.0, commTimeout: 0.3, initTime: 0.5,
      version: 2,             // 1 = esimene versioon, 2 = pärast katsetusi parandatud
      minAge: 6, minAgeZone: 4,             // v2: jälje küpsus (tabamusi) enne CVW/RCTA hoiatust
      cvwLatMaxV2: 4.0,       // v2: kitsam külgvahemik lähenevale sõidukile
    },
  };

  // ------------------------------------------------------------------ abifunktsioonid
  function rng(seed) { // mulberry32
    let a = seed >>> 0;
    return function () {
      a |= 0; a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  function gauss(r) { let u = 0, v = 0; while (u === 0) u = r(); v = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); }
  const deg = Math.PI / 180, kmh = 1 / 3.6;
  const clamp = (x, a, b) => Math.max(a, Math.min(b, x));
  function wrap(a) { while (a > Math.PI) a -= 2 * Math.PI; while (a < -Math.PI) a += 2 * Math.PI; return a; }

  function boxCorners(x, y, psi, L, W) {
    const c = Math.cos(psi), s = Math.sin(psi), hl = L / 2, hw = W / 2;
    return [[hl, hw], [-hl, hw], [-hl, -hw], [hl, -hw]].map(([a, b]) => [x + a * c - b * s, y + a * s + b * c]);
  }
  function segDist(p, a, b) {
    const dx = b[0] - a[0], dy = b[1] - a[1];
    const t = clamp(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy), 0, 1);
    return Math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy);
  }
  function overlap(A, B) { // SAT kahe ristküliku jaoks
    for (const poly of [A, B]) for (let i = 0; i < 4; i++) {
      const p1 = poly[i], p2 = poly[(i + 1) % 4], nx = p2[1] - p1[1], ny = p1[0] - p2[0];
      let aMin = Infinity, aMax = -Infinity, bMin = Infinity, bMax = -Infinity;
      for (const q of A) { const d = q[0] * nx + q[1] * ny; aMin = Math.min(aMin, d); aMax = Math.max(aMax, d); }
      for (const q of B) { const d = q[0] * nx + q[1] * ny; bMin = Math.min(bMin, d); bMax = Math.max(bMax, d); }
      if (aMax < bMin || bMax < aMin) return false;
    }
    return true;
  }
  function polyDist(A, B) {
    if (overlap(A, B)) return 0;
    let d = Infinity;
    for (let i = 0; i < 4; i++) for (const p of A) d = Math.min(d, segDist(p, B[i], B[(i + 1) % 4]));
    for (let i = 0; i < 4; i++) for (const p of B) d = Math.min(d, segDist(p, A[i], A[(i + 1) % 4]));
    return d;
  }
  function segIntersectsBox(a, b, poly) { // kas sirglõik a-b lõikub ristkülikuga (varjestus)
    const inside = (p) => { // kumer hulknurk
      let sgn = 0;
      for (let i = 0; i < 4; i++) {
        const p1 = poly[i], p2 = poly[(i + 1) % 4];
        const cr = (p2[0] - p1[0]) * (p[1] - p1[1]) - (p2[1] - p1[1]) * (p[0] - p1[0]);
        if (cr !== 0) { if (sgn === 0) sgn = Math.sign(cr); else if (Math.sign(cr) !== sgn) return false; }
      }
      return true;
    };
    const N = 24; // proovipunktid lõigul (lõpp-punktid välja jäetud)
    for (let i = 1; i < N; i++) { const t = i / N; if (inside([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])])) return true; }
    return false;
  }
  // world -> ego kehateljestik
  function toBody(ego, x, y) { const c = Math.cos(ego.psi), s = Math.sin(ego.psi), dx = x - ego.x, dy = y - ego.y; return [dx * c + dy * s, -dx * s + dy * c]; }
  function velToBody(ego, vx, vy) { const c = Math.cos(ego.psi), s = Math.sin(ego.psi); return [vx * c + vy * s, -vx * s + vy * c]; }

  // ------------------------------------------------------------------ radari mudel
  // Swerling-1 tuvastustõenäosus: Pd = Pfa^(1/(1+SNR))
  function pDetect(snrDb, pfa) { const s = Math.pow(10, snrDb / 10); return Math.pow(pfa, 1 / (1 + s)); }
  function snrDb(rcs, R, offDeg, blockDb) {
    const pat = 3 * Math.pow(offDeg / 60, 2); // antenni suunadiagrammi kadu
    return P.radar.snr0 + 10 * Math.log10(rcs) - 40 * Math.log10(Math.max(R, 0.5)) - pat - (blockDb || 0);
  }

  function radarScan(sim, side) { // side +1 vasak, -1 parem
    const R = P.radar, ego = sim.ego, r = sim.rand;
    const mx = R.mountX, my = side * R.mountY, bs = side * R.boresightDeg * deg;
    const c = Math.cos(ego.psi), s = Math.sin(ego.psi);
    const mw = [ego.x + mx * c - my * s, ego.y + mx * s + my * c];
    const block = sim.faults['block' + (side > 0 ? 'L' : 'R')] || 0;
    const dets = [];
    for (const tg of sim.targets) {
      // lähim vaateväljas olev punkt sihtmärgi kontuuril (peegelduspunkt)
      const cw = boxCorners(tg.x, tg.y, tg.psi, tg.L, tg.W);
      const cand = [];
      for (let i = 0; i < 4; i++) { const a = cw[i], b = cw[(i + 1) % 4]; for (let k = 0; k < 4; k++) { const u = k / 4; cand.push([a[0] + u * (b[0] - a[0]), a[1] + u * (b[1] - a[1])]); } }
      let best = null, bd = Infinity, bx = 0, by = 0, az = 0, off = 0;
      for (const p of cand) {
        const d = Math.hypot(p[0] - mw[0], p[1] - mw[1]); if (d >= bd) continue;
        const [px, py] = toBody(ego, p[0], p[1]); const a_ = Math.atan2(py - my, px - mx), o_ = Math.abs(wrap(a_ - bs)) / deg;
        if (o_ > R.fovDeg) continue;
        bd = d; best = p; bx = px; by = py; az = a_; off = o_;
      }
      if (!best) continue;
      const dx = bx - mx, dy = by - my, rng_ = Math.hypot(dx, dy);
      if (rng_ < R.rMin || rng_ > R.rMax) continue;
      // varjestus teiste objektidega (parkivad autod)
      let occl = false;
      for (const o of sim.obstacles.concat(sim.targets)) {
        if (o === tg) continue;
        if (segIntersectsBox(mw, best, boxCorners(o.x, o.y, o.psi, o.L, o.W))) { occl = true; break; }
      }
      if (occl) continue;
      const snr = snrDb(tg.rcs, rng_, off, block);
      if (r() > pDetect(snr, R.pfa)) continue;
      // radiaalkiirus (suhteline)
      const [tvx, tvy] = velToBody(ego, tg.v * Math.cos(tg.psi), tg.v * Math.sin(tg.psi));
      const evx = ego.v, rvx = tvx - evx, rvy = tvy; // ego külgkiirus kehateljestikus ~0
      const vr = (rvx * dx + rvy * dy) / rng_;
      const mR = rng_ + gauss(r) * R.sigR, mAz = az + gauss(r) * R.sigAzDeg * deg;
      dets.push({ x: mx + mR * Math.cos(mAz), y: my + mR * Math.sin(mAz), vr: vr + gauss(r) * R.sigV, snr, side, truth: tg.id });
    }
    // valetuvastused (müra, mitmeteeline levi)
    let n = 0; const lam = R.ghostRate; let L = Math.exp(-lam), k = 0, pp = 1;
    do { k++; pp *= r(); } while (pp > L); n = k - 1;
    for (let i = 0; i < n; i++) {
      const rr = R.rMin + r() * 40, az = bs + (r() * 2 - 1) * R.fovDeg * deg;
      dets.push({ x: mx + rr * Math.cos(az), y: my + rr * Math.sin(az), vr: (r() * 2 - 1) * 5, snr: 13, side, truth: null });
    }
    return { dets, blockMetric: block + gauss(r) * 1.0 };
  }

  // ------------------------------------------------------------------ rühmitus
  // Mõlema radari tuvastused, mis on teineteisest < 2,5 m, liidetakse üheks (SNR-iga kaalutud keskmine).
  function cluster(dets) {
    const out = [], used = new Array(dets.length).fill(false);
    for (let i = 0; i < dets.length; i++) {
      if (used[i]) continue; used[i] = true;
      const g = [dets[i]];
      for (let j = i + 1; j < dets.length; j++) if (!used[j] && g.some(d => Math.hypot(d.x - dets[j].x, d.y - dets[j].y) < 2.5)) { used[j] = true; g.push(dets[j]); }
      const w = g.map(d => Math.pow(10, d.snr / 20)), sw = w.reduce((a, b) => a + b, 0);
      out.push({ x: g.reduce((a, d, k) => a + d.x * w[k], 0) / sw, y: g.reduce((a, d, k) => a + d.y * w[k], 0) / sw, vr: g[0].vr,
        snr: Math.max(...g.map(d => d.snr)), side: g[0].side, truth: g[0].truth, n: g.length });
    }
    return out;
  }

  // ------------------------------------------------------------------ jälgimine (KF, püsikiirus)
  function Tracker() { this.tracks = []; this.nextId = 1; }
  Tracker.prototype.step = function (dets, dt, gear) {
    const T = P.trk, q = T.q;
    for (const t of this.tracks) { // ennustus
      if (P.fn.version >= 2 && gear === 'D' && t.miss > 0) t.vy = 0; // v2: mõõtmiseta ennustusel külgkiirust ei ekstrapoleerita
      t.x += t.vx * dt; t.y += t.vy * dt;
      const P_ = t.P;
      // P = F P F' + Q (eraldi x ja y teljel, 2x2)
      for (const ax of ['x', 'y']) {
        const p = P_[ax];
        const p00 = p[0] + dt * (p[1] + p[2]) + dt * dt * p[3] + q * dt ** 4 / 4;
        const p01 = p[1] + dt * p[3] + q * dt ** 3 / 2;
        const p11 = p[3] + q * dt * dt;
        P_[ax] = [p00, p01, p01, p11];
      }
      t.hist.push(0); if (t.hist.length > T.confirmN) t.hist.shift();
    }
    const used = new Set();
    // ahne lähima naabri seostamine
    const pairs = [];
    this.tracks.forEach((t, i) => dets.forEach((d, j) => { const dd = Math.hypot(t.x - d.x, t.y - d.y); if (dd < T.gate) pairs.push([dd, i, j]); }));
    pairs.sort((a, b) => a[0] - b[0]);
    const tUsed = new Set();
    const Rm = 0.35 * 0.35;
    for (const [, i, j] of pairs) {
      if (tUsed.has(i) || used.has(j)) continue;
      tUsed.add(i); used.add(j);
      const t = this.tracks[i], d = dets[j];
      for (const ax of ['x', 'y']) {
        const p = t.P[ax], S = p[0] + Rm, k0 = p[0] / S, k1 = p[2] / S, z = d[ax] - t[ax];
        t[ax] += k0 * z; t['v' + ax] += k1 * z;
        t.P[ax] = [(1 - k0) * p[0], (1 - k0) * p[1], p[2] - k1 * p[0], p[3] - k1 * p[1]];
      }
      t.hist[t.hist.length - 1] = 1; t.miss = 0; t.age++; t.truth = d.truth;
      if (!t.confirmed && t.hist.reduce((a, b) => a + b, 0) >= T.confirmM) t.confirmed = true;
    }
    this.tracks.forEach((t, i) => { if (!tUsed.has(i)) t.miss++; });
    // v2: sõiduki kõrval (rearadari vaatevälja eesserv) ennustatakse kinnitatud jälge kuni 1 s (katvuse auk tsooni esiosas)
    const coast = (t) => P.fn.version >= 2 && gear === 'D' && t.x > -P.ego.L / 2 && Math.abs(t.y) < 5 ? T.delSide : T.delConf;
    this.tracks = this.tracks.filter(t => t.miss < (t.confirmed ? coast(t) : T.delTent));
    dets.forEach((d, j) => {
      if (used.has(j)) return;
      // kui samal küljel on lähedal olemasolev kinnitatud jälg (peegelduspunkt hüppas), päritakse tekkekoht
      let bX = d.x;
      for (const t of this.tracks) if (t.confirmed && Math.sign(t.y) === Math.sign(d.y) && Math.hypot(t.x - d.x, t.y - d.y) < 6) bX = Math.min(bX, t.birthX);
      this.tracks.push({ id: this.nextId++, birthX: bX, x: d.x, y: d.y, vx: 0, vy: 0, hist: [1], miss: 0, age: 1, confirmed: false, truth: d.truth,
        P: { x: [0.3, 0, 0, 100], y: [0.3, 0, 0, 100] } });
    });
    return this.tracks.filter(t => t.confirmed);
  };

  // ------------------------------------------------------------------ funktsiooniloogika
  const ST = { OFF: 'OFF', INIT: 'INIT', STANDBY: 'OOTEL', BSD: 'BSD_AKTIIVNE', RCTA: 'RCTA_AKTIIVNE', FAULT: 'RIKE' };

  function Fn() {
    this.state = ST.INIT; this.tInit = 0; this.bsdOn = false;
    this.warn = { L: 0, R: 0 }; this.rcta = { L: 0, R: 0 }; this.interv = null; this.rctb = null;
    this.blockT = { L: 0, R: 0 }; this.lastRx = { L: 0, R: 0 }; this.msg = '';
  }
  Fn.prototype.step = function (sim, tracks, rx) {
    const F = P.fn, ego = sim.ego, t = sim.t, dt = P.dt, W = P.ego.W, xr = -P.ego.L / 2;
    const vkmh = Math.abs(ego.v) / kmh;
    const out = { ttcMin: Infinity, cvw: false, objs: [] };
    // --- diagnostika
    for (const s of ['L', 'R']) {
      if (rx[s]) { this.lastRx[s] = t; this.blockT[s] = rx[s].blockMetric > F.blockThrDb ? this.blockT[s] + dt : 0; }
    }
    const blocked = ['L', 'R'].filter(s => this.blockT[s] >= F.blockTime);
    const comm = ['L', 'R'].filter(s => t - this.lastRx[s] > F.commTimeout);
    // --- olekumasin
    if (!sim.sysEnabled) this.state = ST.OFF;
    else if (this.state === ST.OFF) { this.state = ST.INIT; this.tInit = t; }
    if (this.state === ST.INIT && t - this.tInit >= F.initTime) this.state = ST.STANDBY;
    if (this.state !== ST.OFF && this.state !== ST.INIT) {
      if (blocked.length || comm.length) {
        if (this.state !== ST.FAULT) { this.state = ST.FAULT; this.faultT = t; }
        this.msg = blocked.length ? 'Pimenurga abi ei ole saadaval: andur blokeeritud (' + blocked.join(',') + ')' : 'Pimenurga abi rike: andmeside (' + comm.join(',') + ')';
      } else {
        if (this.state === ST.FAULT) this.msg = '';
        if (ego.gear === 'R' && vkmh <= F.rctaVmaxKmh) this.state = ST.RCTA;
        else if (ego.gear === 'D') {
          if (vkmh >= F.vBsdOnKmh) this.bsdOn = true; else if (vkmh < F.vBsdOffKmh) this.bsdOn = false;
          this.state = this.bsdOn ? ST.BSD : ST.STANDBY;
        } else this.state = ST.STANDBY;
      }
    }
    this.warn = { L: 0, R: 0 }; this.rcta = { L: 0, R: 0 };
    let req = { ay: null, ax: null };
    // --- BSD / CVW
    if (this.state === ST.BSD) {
      const vyEgo = ego.vy || 0;
      for (const tr of tracks) {
        const side = tr.y > 0 ? 'L' : 'R', sg = tr.y > 0 ? 1 : -1, lat = sg * tr.y - W / 2;
        const vAbs = Math.hypot(tr.vx + ego.v, tr.vy);
        if (vAbs < F.statSuppress) continue;              // paigalolev objekt
        // v2: hüsterees -- kui samal küljel juba hoiatati, on tsoon 0,5 m laiem ja pikem (hoiatus ei katke tsooni serval)
        const hy = (F.version >= 2 && this.prevWarn && this.prevWarn[side] >= 1) ? 0.5 : 0;
        let inZone = tr.x >= xr - F.zoneBehind - hy && tr.x <= F.zoneFrontX + hy && lat >= F.zoneLatMin - hy && lat <= F.zoneLatMax + 2 * hy;
        if (inZone && tr.vx < F.overtakeSuppress) inZone = false; // ego sõidab objektist mööda
        if (inZone && F.version >= 2 && tr.age < F.minAgeZone) inZone = false; // v2: kiiruse hinnang peab olema koondunud
        if (inZone && F.version >= 2 && tr.birthX > xr - 1.0 && tr.vx <= 1.5) inZone = false; // v2: eestpoolt tulnud (möödasõidetav) objekt
        let cvw = false, ttc = Infinity;
        const v2 = F.version >= 2, latMax = v2 ? F.cvwLatMaxV2 : F.cvwLatMax;
        if (!inZone && tr.x < xr - F.zoneBehind && tr.vx > 0.5 && lat >= F.zoneLatMin && lat <= latMax && -tr.x < F.cvwRange && (!v2 || tr.age >= F.minAge)) {
          ttc = (xr - F.zoneBehind - tr.x) / tr.vx;
          if (ttc <= F.cvwTtc) cvw = true;
        }
        out.ttcMin = Math.min(out.ttcMin, ttc);
        if (inZone || cvw) {
          this.warn[side] = Math.max(this.warn[side], 1); if (cvw) out.cvw = true;
          const intent = (ego.signal === sg) || (sg * vyEgo > F.lcIntentVy);
          if (intent) this.warn[side] = 2;
          out.objs.push({ id: tr.id, side, inZone, cvw, ttc });
          // sekkumine: rajavahetus ilma tähelepanuta (külgliikumine, suunatuld pole)
          const lcMove = sg * vyEgo > F.lcIntentVy && sg * (ego.y - ego.laneY) > 0.3;
          if (sim.intervEnabled && lcMove && vkmh >= F.intervVmin && vkmh <= F.intervVmax && (inZone || ttc < 1.5) && !this.interv)
            this.interv = { side: sg, t0: t };
          if (this.interv && this.interv.side === sg && inZone) this.interv.lastOcc = t;
        }
      }
    }
    if (F.version >= 2 && this.state === ST.BSD) { // v2: hoiatust hoitakse veel 0,3 s pärast tingimuse kadumist
      this.holdT = this.holdT || { L: -1, R: -1 };
      for (const sd of ['L', 'R']) {
        if (this.warn[sd] >= 1) this.holdT[sd] = t;
        else if (this.holdT[sd] >= 0 && t - this.holdT[sd] <= 0.3) this.warn[sd] = 1;
      }
    }
    this.prevWarn = Object.assign({}, this.warn);
    if (this.interv) {
      const v2 = F.version >= 2;
      // v1: kestus fikseeritud, aeglustus 1 m/s²; v2: hoitakse kuni tsoon on vaba, aeglustust ei ole
      const done = v2 ? (t - this.interv.t0 > F.intervDur && t - (this.interv.lastOcc || 0) > 0.5) : (t - this.interv.t0 > F.intervDur);
      if (done) this.interv = null;
      else { this.warn[this.interv.side > 0 ? 'L' : 'R'] = 3; req.ay = 'center'; req.ax = v2 ? null : -1.0; }
    }
    // --- RCTA / RCTB
    if (this.state === ST.RCTA) {
      for (const tr of tracks) {
        const xUp = F.version >= 2 ? P.ego.L / 2 : xr + 1.0; // v2: konflikt ka ego külje kõrval (ego liigub objekti teele)
        if (tr.x > xUp || tr.x < xr - F.rctaBehind - 15 || Math.abs(tr.y) > F.rctaLatRange) continue;
        const sg = tr.y > 0 ? 1 : -1, toward = -sg * tr.vy;    // külgkiirus ego telje suunas
        if (toward < F.rctaVtMin) continue;
        if (F.version >= 2 && tr.age < F.minAge) continue;
        const latGap = Math.abs(tr.y) - (W / 2 + 0.5);
        const tc = Math.max(latGap, 0) / toward;
        // objekti asukoht ristumise hetkel peab jääma ego tagurdusraja ette
        const xAt = tr.x + tr.vx * tc;
        if (xAt < xr - F.rctaBehind || xAt > xUp) continue;
        out.ttcMin = Math.min(out.ttcMin, tc);
        const v2 = F.version >= 2;
        if (v2 && sim.rctbEnabled && ego.v < -0.3 && !this.rctb && tc <= F.rctaTtcV2 + 2.0) {
          // v2: ego siseneks objekti sõidurajale enne, kui objekt on möödunud -> pidurda kohe
          const vb = Math.abs(ego.v), dStop = vb * F.brakeLatency + vb * vb / (2 * F.rctbDecel);
          if ((xr - dStop - F.rctbMargin) < tr.x) this.rctb = { t0: t, stopped: false, why: 'intrude' };
        }
        if (tc <= (v2 ? F.rctaTtcV2 : F.rctaTtc)) {
          const side = sg > 0 ? 'L' : 'R'; this.rcta[side] = 1;
          out.objs.push({ id: tr.id, side, ttc: tc });
          // v1: pidurdus ainult TTC järgi; v2: lisaks pidurdus, kui peatumisteekond viiks ego objekti sõidurajale
          if (sim.rctbEnabled && ego.v < -0.3 && tc <= F.rctbTtc && !this.rctb) this.rctb = { t0: t, stopped: false, why: 'ttc' };
        }
      }
    }
    if (this.rctb) {
      if (Math.abs(ego.v) < 0.05 && !this.rctb.stopped) { this.rctb.stopped = true; this.rctb.tStop = t; }
      // v2: pidurit hoitakse, kuni tagurdusrada on objektidest vaba
      const busy = F.version >= 2 && tracks.some(tr => tr.x > xr - F.rctaBehind && tr.x < xr + 1.0 && Math.abs(tr.y) < W / 2 + 1.5);
      if (this.rctb.stopped && t - this.rctb.tStop > F.rctbHold && !busy) this.rctb = null;
      else req.ax = 'rctb';
    }
    if (this.state === ST.FAULT || this.state === ST.OFF) { this.warn = { L: 0, R: 0 }; this.rcta = { L: 0, R: 0 }; this.interv = null; this.rctb = null; req = { ay: null, ax: null }; }
    out.req = req;
    return out;
  };

  // ------------------------------------------------------------------ simulatsioon
  function Sim(scn, opts) {
    opts = opts || {};
    this.scn = scn; this.t = 0; this.rand = rng(opts.seed || 1);
    this.sysEnabled = opts.sysEnabled !== false;
    this.intervEnabled = opts.intervEnabled !== undefined ? opts.intervEnabled : scn.interv !== false;
    this.rctbEnabled = opts.rctbEnabled !== undefined ? opts.rctbEnabled : scn.rctb !== false;
    this.faults = Object.assign({}, scn.faults || {}, opts.faults || {});
    const jit = opts.jitter ? (a) => (this.rand() * 2 - 1) * a : () => 0;
    const e = scn.ego;
    this.ego = { x: e.x || 0, y: e.y || 0, psi: (e.psiDeg || 0) * deg, v: (e.vKmh || 0) * kmh * (e.gear === 'R' ? -1 : 1), vy: 0,
      gear: e.gear || 'D', signal: 0, laneY: e.y || 0, ax: 0 };
    this.targets = (scn.targets || []).map((t, i) => ({ id: i + 1, kind: t.kind || 'auto', x: t.x + jit(t.jx ?? 0.5), y: t.y, psi: (t.psiDeg || 0) * deg,
      v: (t.vKmh + jit(t.jv ?? 2)) * kmh, L: t.L || 4.5, W: t.W || 1.8, rcs: t.rcs || 10, script: t.script || null }));
    this.obstacles = (scn.obstacles || []).map(o => ({ x: o.x, y: o.y, psi: (o.psiDeg || 0) * deg, L: o.L || 4.6, W: o.W || 1.85, kind: 'park' }));
    this.trk = new Tracker(); this.fn = new Fn(); this.log = []; this.collision = false; this.minDist = Infinity; this.manual = null;
    this.driver = Object.assign({ reactive: false, reaction: 1.2 }, scn.driver || {}, opts.driver || {});
    this.driverBrake = false; this.firstWarnT = null;
  }
  Sim.prototype.driverInput = function () {
    const ego = this.ego, d = this.scn.ego, t = this.t;
    let ax = 0, yT = ego.laneY, sig = 0;
    if (this.manual) return this.manual;
    // stsenaariumi skript: rajavahetus
    if (d.lc && t >= d.lc.t) { yT = (d.y || 0) + d.lc.dy; if (d.lc.signal) sig = Math.sign(d.lc.dy); }
    if (d.signalAt !== undefined && t >= d.signalAt) sig = d.signalSide || 1;
    if (ego.gear === 'R') { // tagurdamine: kiirendus kuni sihtkiiruseni, peatus sihtkohas
      const vT = (d.revKmh || 5.4) * kmh, start = d.revStart || 0.5;
      const dist = d.revDist || 6;
      const moved = Math.hypot(ego.x - (d.x || 0), ego.y - (d.y || 0));
      if (t < start || moved >= dist) ax = clamp(-ego.v * 4, -4, 4);
      else ax = clamp((-vT - ego.v) * 2, -1.5, 1.5);
    }
    if (d.accel) ax = d.accel;
    // reageeriv juht pidurdab hoiatuse järel reaktsiooniaja möödudes
    if (this.driver.reactive && this.firstWarnT !== null && t - this.firstWarnT >= this.driver.reaction) {
      if (ego.gear === 'R') { this.driverBrake = true; ax = clamp(-ego.v * 6, 0, 4); }
      else yT = ego.laneY; // loobub rajavahetusest
    }
    return { ax, yT, sig };
  };
  Sim.prototype.step = function () {
    const dt = P.dt, ego = this.ego;
    // 1) andurid
    const rx = {};
    if (!this.faults.commL) rx.L = radarScan(this, 1);
    if (!this.faults.commR) rx.R = radarScan(this, -1);
    const dets = cluster([].concat(rx.L ? rx.L.dets : [], rx.R ? rx.R.dets : []));
    // 2) jälgimine
    const tracks = this.trk.step(dets, dt, this.ego.gear);
    // 3) funktsioon
    const fo = this.fn.step(this, tracks, rx);
    const anyWarn = this.fn.warn.L || this.fn.warn.R || this.fn.rcta.L || this.fn.rcta.R;
    if (anyWarn && this.firstWarnT === null) this.firstWarnT = this.t;
    // 4) juht + täiturid
    const di = this.driverInput();
    ego.signal = di.sig;
    let ax = di.ax, yT = di.yT, ayMax = 2.0;
    if (fo.req.ay === 'center') { yT = ego.laneY; ayMax = P.fn.intervAyMax; }
    if (typeof fo.req.ax === 'number') ax = Math.min(ax, fo.req.ax);
    if (fo.req.ax === 'rctb') ax = clamp(-ego.v * 20, -P.fn.rctbDecel, P.fn.rctbDecel); // pidurdab tagurdamise
    // külgdünaamika (PD rajavalik) — ainult edasisõidul
    // sõiduraja viide (kaamera): kui sõiduk on üle rea joone, on uus rida võrdlusrida
    if (ego.gear === 'D' && Math.abs(ego.y - ego.laneY) > LANE / 2 && !this.fn.interv) ego.laneY += Math.sign(ego.y - ego.laneY) * LANE;
    if (ego.gear === 'D' && ego.v > 1) {
      const ay = clamp(1.2 * (yT - ego.y) - 2.0 * ego.vy, -ayMax, ayMax);
      ego.vy += ay * dt; ego.y += ego.vy * dt;
      ego.x += ego.v * dt;
    } else {
      ego.x += ego.v * Math.cos(ego.psi) * dt; ego.y += ego.v * Math.sin(ego.psi) * dt;
    }
    const vPrev = ego.v; ego.v += ax * dt;
    if (ego.gear === 'R' && ego.v > 0 && vPrev <= 0) ego.v = 0;
    if (ego.gear === 'D' && ego.v < 0) ego.v = 0;
    ego.ax = ax;
    // sihtmärgid
    for (const tg of this.targets) {
      if (tg.script && tg.script.stopAt !== undefined && this.t >= tg.script.stopAt) tg.v = Math.max(0, tg.v - 6 * dt);
      tg.x += tg.v * Math.cos(tg.psi) * dt; tg.y += tg.v * Math.sin(tg.psi) * dt;
    }
    // 5) kokkupõrge ja vahemaa
    const eb = boxCorners(ego.x, ego.y, ego.gear === 'D' ? Math.atan2(ego.vy, Math.max(ego.v, 1)) : ego.psi, P.ego.L, P.ego.W);
    for (const tg of this.targets) {
      const d = polyDist(eb, boxCorners(tg.x, tg.y, tg.psi, tg.L, tg.W));
      this.minDist = Math.min(this.minDist, d);
      if (d === 0 && !this.collision) { this.collision = true; this.collT = this.t; }
    }
    const truth = { L: 0, R: 0 };
    for (const tg of this.targets) {
      const cw = boxCorners(tg.x, tg.y, tg.psi, tg.L, tg.W).map(p => toBody(ego, p[0], p[1]));
      const xmin = Math.min(...cw.map(p => p[0])), xmax = Math.max(...cw.map(p => p[0]));
      const ymin = Math.min(...cw.map(p => p[1])), ymax = Math.max(...cw.map(p => p[1]));
      const xr = -P.ego.L / 2, F = P.fn, W2 = P.ego.W / 2;
      const xOk = xmax >= xr - F.zoneBehind && xmin <= F.zoneFrontX;
      if (xOk && ymin <= W2 + F.zoneLatMax && ymin >= W2 + F.zoneLatMin - 0.3) truth.L = 1;
      if (xOk && -ymax <= W2 + F.zoneLatMax && -ymax >= W2 + F.zoneLatMin - 0.3) truth.R = 1;
    }
    this.t += dt;
    const rec = { zL: truth.L, zR: truth.R, t: +this.t.toFixed(3), state: this.fn.state, wL: this.fn.warn.L, wR: this.fn.warn.R, rL: this.fn.rcta.L, rR: this.fn.rcta.R,
      interv: !!this.fn.interv, rctb: !!this.fn.rctb, ttc: fo.ttcMin, egoX: ego.x, egoY: ego.y, egoV: ego.v, egoVy: ego.vy, nTr: tracks.length, nDet: dets.length,
      msg: this.fn.msg, dist: this.minDist, coll: this.collision };
    this.log.push(rec);
    this.last = { dets, tracks, fo, rx };
    return rec;
  };

  // ------------------------------------------------------------------ katsestsenaariumid
  // Maantee: ego oma sõidurea keskel (y=0), rea laius 3,5 m; x ettepoole, y vasakule.
  // Parkla: ego nina +y suunas (psi=90°), tagurdab -y suunas sõiduteele, ristuv liiklus x-teljel.
  const LANE = 3.5;
  // UN R79 ESF: sekkumine, kokkupõrget ei ole, sõiduk ei lahku algselt sõidurajalt (külg <= rea joon)
  function laneJudge(s) {
    const lim = LANE / 2 - P.ego.W / 2, iv = s.log.findIndex(r => r.interv);
    const maxY = Math.max(...s.log.map(r => Math.abs(r.egoY)));
    const warnAtStart = iv >= 0 && s.log[iv].wL >= 1;
    return { pass: iv >= 0 && !s.collision && maxY <= lim + 1e-9 && warnAtStart, lat: maxY };
  }
  // R151 põhimõte: hoiatus ei katke, kuni sihtmärk on tsoonis
  function contJudge(s, side) {
    const entry = s.log.findIndex(r => r['z' + side] && r.state === 'BSD_AKTIIVNE');
    if (entry < 0) return { pass: false, lat: null };
    let gap = 0, maxGap = 0, drops = 0;
    for (let i = entry + 6; i < s.log.length; i++) {
      const r = s.log[i];
      if (r['z' + side] && !r['w' + side]) { gap += P.dt; if (gap === P.dt) drops++; maxGap = Math.max(maxGap, gap); } else gap = 0;
    }
    return { pass: drops === 0, lat: maxGap };
  }
  function zoneJudge(s, side) {
    const other = side === 'L' ? 'R' : 'L';
    const entry = s.log.find(r => r['z' + side] && r.state === 'BSD_AKTIIVNE');
    const on = s.log.find(r => r['w' + side] >= 1);
    const lat = entry && on ? on.t - entry.t : null;
    return { pass: !!entry && !!on && lat <= 0.3 + 1e-9 && !s.log.some(r => r['w' + other]), lat };
  }
  const parkRow = (xs, len) => xs.map(x => ({ x, y: 0, psiDeg: 90, L: len || 4.6, W: 1.85 }));
  const AISLE_Y = -2.35 - 3.2; // ristuva liikluse sõidurea kesk (ego tagumisest kaitserauast 3,2 m)
  const SCN = [
    { id: 'TC01', grp: 'BSD', name: 'Sõiduk vasakus pimenurgas', T: 6,
      ego: { vKmh: 80 }, targets: [{ x: -12, y: LANE, vKmh: 85, jv: 1 }],
      req: 'N-03', expect: 'Vasak hoiatus L1 hiljemalt 300 ms pärast tsooni sisenemist; paremat hoiatust ei ole',
      judge: (s) => zoneJudge(s, 'L') },
    { id: 'TC02', grp: 'BSD', name: 'Pimenurk + suunatuli vasakule', T: 6,
      ego: { vKmh: 80, signalAt: 5.0, signalSide: 1 }, targets: [{ x: -12, y: LANE, vKmh: 85, jv: 1 }],
      req: 'N-04', expect: 'Suunatule sisselülitamisel tõuseb hoiatus tasemele L2 ≤ 200 ms',
      judge: (s) => { const on = s.log.find(r => r.t > 5.0 && r.wL === 2); return { pass: !!on && on.t - 5.0 <= 0.2 + 1e-9, lat: on ? on.t - 5.0 : null }; } },
    { id: 'TC03', grp: 'BSD', name: 'Sõiduk paremas pimenurgas', T: 6,
      ego: { vKmh: 80 }, targets: [{ x: -12, y: -LANE, vKmh: 85, jv: 1 }],
      req: 'N-03', expect: 'Parem hoiatus L1 hiljemalt 300 ms pärast tsooni sisenemist; vasakut hoiatust ei ole',
      judge: (s) => zoneJudge(s, 'R') },
    { id: 'TC04', grp: 'BSD', name: 'Kiiresti lähenev sõiduk (Δv = +25 km/h)', T: 10,
      ego: { vKmh: 80 }, targets: [{ x: -45, y: LANE, vKmh: 105, jv: 0 }],
      req: 'N-05', expect: 'Hoiatus enne, kui sõiduk jõuab pimenurga tsooni (TTC ≥ 2,0 s)',
      judge: (s) => { const on = s.log.find(r => r.wL >= 1); const tg = s.ttcAtWarn; return { pass: !!on && tg !== null && tg >= 2.0, lat: null, ttc: tg }; } },
    { id: 'TC05', grp: 'BSD', name: 'Sõiduk ülejärgmises reas (7 m)', T: 8,
      ego: { vKmh: 80 }, targets: [{ x: -3.5, y: 2 * LANE, vKmh: 80 }, { x: -30, y: 2 * LANE, vKmh: 100 }],
      req: 'N-06', expect: 'Hoiatust ei ole (valehoiatuse kontroll)',
      judge: (s) => ({ pass: !s.log.some(r => r.wL || r.wR), lat: null }) },
    { id: 'TC06', grp: 'BSD', name: 'Ego sõidab aeglasemast veokist mööda', T: 9,
      ego: { vKmh: 90 }, targets: [{ x: 12, y: LANE, vKmh: 60, L: 12, W: 2.5, rcs: 50 }],
      req: 'N-06', expect: 'Möödasõidetav veok ei tekita hoiatust',
      judge: (s) => ({ pass: !s.log.some(r => r.wL), lat: null }) },
    { id: 'TC07', grp: 'BSD', name: 'Madal kiirus (8 km/h)', T: 6,
      ego: { vKmh: 8 }, targets: [{ x: -2.5, y: LANE, vKmh: 8 }],
      req: 'N-02', expect: 'Süsteem ootel, hoiatust ei ole',
      judge: (s) => ({ pass: !s.log.some(r => r.wL || r.wR) && s.log.slice(-1)[0].state === 'OOTEL', lat: null }) },
    { id: 'TC08', grp: 'Sekkumine', name: 'Tähelepanematu rajavahetus, sekkumine SEES', T: 10,
      ego: { vKmh: 100, lc: { t: 4.0, dy: LANE, signal: false } }, targets: [{ x: -12, y: LANE, vKmh: 105, jv: 1 }], interv: true,
      req: 'N-07', expect: 'Sekkumine käivitub, kokkupõrget ei toimu, sõiduk ei lahku algselt sõidurajalt (UN R79 ESF)',
      judge: (s) => laneJudge(s) },
    { id: 'TC09', grp: 'Sekkumine', name: 'Sama, sekkumine VÄLJAS (võrdlus)', T: 10, ref: true,
      ego: { vKmh: 100, lc: { t: 4.0, dy: LANE, signal: false } }, targets: [{ x: -12, y: LANE, vKmh: 105, jv: 1 }], interv: false,
      req: '—', expect: 'Võrdluskatse: hoiatus on, kuid juht ei reageeri',
      judge: (s) => ({ pass: null, lat: null }) },
    { id: 'TC10', grp: 'BSD', name: 'Mootorratas vasakus pimenurgas', T: 6,
      ego: { vKmh: 80 }, targets: [{ x: -12, y: LANE - 0.8, vKmh: 85, jv: 1, L: 2.2, W: 0.8, rcs: 1.0, kind: 'mootorratas' }],
      req: 'N-03', expect: 'Vasak hoiatus L1 hiljemalt 300 ms pärast tsooni sisenemist',
      judge: (s) => zoneJudge(s, 'L') },
    { id: 'TC11', grp: 'RCTA', name: 'Ristuv auto vasakult, reageeriv juht', T: 7,
      ego: { psiDeg: 90, gear: 'R', vKmh: 0, revKmh: 5.4, revDist: 6 }, driver: { reactive: true, reaction: 1.2 }, rctb: false,
      obstacles: parkRow([-2.6, 2.6]), targets: [{ x: -20, y: AISLE_Y, vKmh: 15 }],
      req: 'N-08', expect: 'Hoiatus TTC ≥ 2,0 s; juht peatub, kokkupõrget ei toimu',
      judge: (s) => ({ pass: s.ttcAtWarn !== null && s.ttcAtWarn >= 2.0 && !s.collision, ttc: s.ttcAtWarn }) },
    { id: 'TC12', grp: 'RCTA', name: 'Ristuv auto vasakult, juht ei reageeri, RCTB', T: 7,
      ego: { psiDeg: 90, gear: 'R', vKmh: 0, revKmh: 5.4, revDist: 6 }, rctb: true,
      obstacles: parkRow([-2.6, 2.6]), targets: [{ x: -20, y: AISLE_Y, vKmh: 15 }],
      req: 'N-09', expect: 'Automaatpidurdus peatab sõiduki, kokkupõrget ei toimu',
      judge: (s) => ({ pass: s.log.some(r => r.rctb) && !s.collision, ttc: s.ttcAtWarn }) },
    { id: 'TC13', grp: 'RCTA', name: 'Ristuv auto kaubiku varjus, RCTB', T: 7,
      ego: { psiDeg: 90, gear: 'R', vKmh: 0, revKmh: 5.4, revDist: 6 }, rctb: true,
      obstacles: [{ x: -2.7, y: -1.2, psiDeg: 90, L: 7.0, W: 2.1 }, { x: 2.6, y: 0, psiDeg: 90, L: 4.6, W: 1.85 }],
      targets: [{ x: -20, y: AISLE_Y, vKmh: 15 }],
      req: 'N-08, N-09', expect: 'SOTIF-katse: hoiatus ja pidurdus vaatamata varjestusele',
      judge: (s) => ({ pass: s.ttcAtWarn !== null && !s.collision, ttc: s.ttcAtWarn }) },
    { id: 'TC14', grp: 'RCTA', name: 'Jalakäija paremalt (5 km/h)', T: 7,
      ego: { psiDeg: 90, gear: 'R', vKmh: 0, revKmh: 3.6, revDist: 5 }, rctb: true,
      obstacles: parkRow([-2.6, 2.6]), targets: [{ x: 5.5, y: AISLE_Y + 1.0, psiDeg: 180, vKmh: 5, L: 0.5, W: 0.6, rcs: 0.5, jv: 0.5, kind: 'jalakäija' }],
      req: 'N-08', expect: 'Hoiatus parema poole kohta enne ristumist',
      judge: (s) => ({ pass: s.log.some(r => r.rR) && !s.collision, ttc: s.ttcAtWarn }) },
    { id: 'TC15', grp: 'RCTA', name: 'Auto sõidab ego tagant eemale', T: 7,
      ego: { psiDeg: 90, gear: 'R', vKmh: 0, revKmh: 5.4, revDist: 3 }, rctb: true,
      obstacles: parkRow([-2.6, 2.6]), targets: [{ x: 1.0, y: AISLE_Y, vKmh: 15 }],
      req: 'N-06', expect: 'Hoiatust ei ole',
      judge: (s) => ({ pass: !s.log.some(r => r.rL || r.rR), ttc: null }) },
    { id: 'TC16', grp: 'Diagnostika', name: 'Vasak radar blokeeritud (vesi, 20 dB)', T: 5,
      ego: { vKmh: 80 }, targets: [{ x: -12, y: LANE, vKmh: 85 }], faults: { blockL: 20 },
      req: 'N-10', expect: 'Rike tuvastatakse ≤ 1,5 s, juhti teavitatakse, hoiatused välja',
      judge: (s) => { const f = s.log.find(r => r.state === 'RIKE'); return { pass: !!f && f.t <= 1.5 && !!f.msg, lat: f ? f.t : null }; } },
    { id: 'TC17', grp: 'Diagnostika', name: 'Parema radari andmeside katkeb', T: 5,
      ego: { vKmh: 80 }, targets: [], faults: { commR: true },
      req: 'N-10', expect: 'Rike tuvastatakse hiljemalt 0,8 s pärast käivitust (käivitustest 0,5 s + side ajalõpp 0,3 s)',
      judge: (s) => { const f = s.log.find(r => r.state === 'RIKE'); return { pass: !!f && f.t <= 0.5 + 0.3 + 1e-9, lat: f ? f.t : null }; } },
    { id: 'TC18', grp: 'BSD', name: 'Aeglaselt mööduv auto (Δv = +3 km/h), hoiatuse katkematus', T: 16,
      ego: { vKmh: 80 }, targets: [{ x: -10, y: LANE, vKmh: 83, jv: 1 }],
      req: 'N-13', expect: 'Hoiatus ei katke, kuni sõiduk on tsoonis (UN R151 põhimõte)',
      judge: (s) => contJudge(s, 'L') },
    { id: 'TC19', grp: 'Sekkumine', name: 'NHTSA BSI: rajavahetus suunatulega, 72,4 km/h', T: 10,
      ego: { vKmh: 72.4, lc: { t: 4.0, dy: LANE, signal: true } }, targets: [{ x: -12, y: LANE, vKmh: 77.4, jv: 1 }], interv: true,
      req: 'N-07', expect: 'Sekkumine ka sisselülitatud suunatulega; kokkupõrget ei ole, rajalt ei lahku',
      judge: (s) => laneJudge(s) },
    { id: 'TC20', grp: 'Sekkumine', name: 'NHTSA BSI valepositiivne: auto ülejärgmises reas', T: 10,
      ego: { vKmh: 72.4, lc: { t: 4.0, dy: LANE, signal: true } }, targets: [{ x: -8, y: 2 * LANE, vKmh: 77.4, jv: 1 }], interv: true,
      req: 'N-06, N-07', expect: 'Sekkumist ei ole, rajavahetus õnnestub',
      judge: (s) => ({ pass: !s.log.some(r => r.interv) && !s.collision && s.log[s.log.length - 1].egoY > LANE - 0.3, lat: null }) },
  ];

  function runScenario(scn, opts) {
    const s = new Sim(scn, opts);
    s.ttcAtWarn = null;
    const n = Math.round(scn.T / P.dt);
    for (let i = 0; i < n; i++) {
      const r = s.step();
      if (s.ttcAtWarn === null && (r.wL || r.wR || r.rL || r.rR)) {
        // tegelik (tõene) aeg tsooni / ristumiseni hoiatuse hetkel arvutatakse jälje TTC põhjal
        s.ttcAtWarn = isFinite(r.ttc) ? r.ttc : 0;
      }
    }
    const j = scn.judge(s);
    return Object.assign({ id: scn.id, collision: s.collision, minDist: s.minDist, maxInterv: s.log.some(r => r.interv), rctb: s.log.some(r => r.rctb),
      firstWarn: s.firstWarnT, ttcAtWarn: s.ttcAtWarn }, j, { log: opts && opts.keepLog ? s.log : undefined });
  }

  const api = { P, SCN, Sim, runScenario, pDetect, snrDb, boxCorners, toBody, rng, LANE, AISLE_Y, kmh, deg };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.BSDSIM = api;
})(typeof window !== 'undefined' ? window : globalThis);
