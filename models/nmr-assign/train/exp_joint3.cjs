// SPDX-License-Identifier: MIT
// HSQC の測り直し：正解の帰属を使わずに、交差ピークの座標だけから解く（2026-12-02）。評価の主の道具（「全体の 30 位まで」、評価の 1,061 構造）。
//   node exp_joint3.cjs [出力の JSON]      作業のフォルダは環境変数 NMR_WORK（無ければ、このファイルの隣の work）。環境変数 LIMIT=件数、MISS=交差ピークの無い信号に入る時の点（既定 2）、EDITED=1 で位相つき HSQC の条件も測る
// 前の版（exp_joint2.cjs。ここには入れていない）の HSQC は、交差ピークを作ったあとも正解を使って「どの炭素・H が交差ピークに入り、どの 1D の信号が残るか」を決めていた。
// ここでは、同じ観測（汚した交差ピーク）について 2 通りを測る：
//   旧  正解で分ける（exp_joint2 と同じ形）
//   新  正解を使わない：
//       1. 交差ピークを、座標の近さだけで 1D の信号につなぐ（¹³C は ±WC ppm、¹H は ±WH ppm のいちばん近い信号）。
//       2. 炭素の側を 1 つの問題として解く：H の付いた炭素（CH の単位）は交差ピークか、交差ピークの無い ¹³C の信号（点 MISS）に入る。
//          H の付かない炭素は ¹³C の信号だけ。上位 K1 案。
//       3. 案ごとに、交差ピークから決まる H の帰属を引いた残り（N/O に付いた H、交差ピークの無かった CH の H）を、¹H の残りの積分で解く。
//       4. 全体の案を点の和で並べ直し、同じ帰属の重複を除いて、上位 30 に正解があるかを見る。
// 観測を作る所（どの交差ピークが欠けるか・揺れ・重なり・偽物）は正解から作る（模擬なので当然）。解く側は正解を見ない。
// 「値の無い組は外す」は前と同じ（どの組に値が無いかは使う。実物では分からない条件）。
const fs = require('fs'), path = require('path');
const G = require('../js/molgroups.js'), E = require('../js/envpred.js'), A = require('../js/assign.js'), AX = require('./lib_exp/assign_hsqc.js');
const DATA = process.env.NMR_WORK ? path.resolve(process.env.NMR_WORK) : path.join(__dirname, 'work'), OUT = process.argv[2];
// 汚し方：MISSRATE（交差ピークの欠ける割合、既定 0.15）、JIT（座標の揺れの倍率、既定 1）、FAKES=0 で偽物なし。MISS の既定は −ln(MISSRATE)（0 の時は 6）。BIG=1 で炭素の組が 11 以上だけ、QUICK=1 で旧と組の形の汚した条件だけ
const MISSRATE = process.env.MISSRATE != null ? +process.env.MISSRATE : 0.15, JIT = process.env.JIT != null ? +process.env.JIT : 1, FAKES = process.env.FAKES !== '0', BIG = process.env.BIG === '1', QUICK = process.env.QUICK === '1';
const LIMIT = +process.env.LIMIT || 0, MISS = process.env.MISS != null ? +process.env.MISS : (MISSRATE > 0 ? +(-Math.log(MISSRATE)).toFixed(2) : 6), EDITED = process.env.EDITED === '1';
const BOUND = process.env.BOUND !== '0', UNITS_ON = process.env.UNITS_L === '1' ? ['X', 'B', 'L'] : ['X', 'B'];
const LINK = process.env.LINK || 'nearest', ONLY = process.env.ONLY === 'pair';
const WC = 0.75, WH = 0.075, K = 30, K1 = +process.env.K1 || 30;
const zOf = s => ({ H: 1, C: 6 })[s] || 99 + s.charCodeAt(0) * 7 + (s.charCodeAt(1) || 0);
const load = n => fs.readFileSync(path.join(DATA, n), 'utf8').trim().split(/\r?\n/).map(l => {
  const r = JSON.parse(l), atoms = r.atoms.map(s => ({ z: zOf(s), nbr: [] }));
  r.bonds.forEach(b => { atoms[b[0]].nbr.push(b[1]); atoms[b[1]].nbr.push(b[0]); });
  return { id: r.id, nucleus: r.nucleus, symbols: r.atoms, bonds: r.bonds, atoms, shifts: r.shifts, skey: r.atoms.join('') + '|' + JSON.stringify(r.bonds) };
});
const t0 = Date.now(), all = load('nmrshiftdb2_train_hfill.jsonl').concat(load('nmrshiftdb2_valid_hfill.jsonl'));
const molHash = r => E.hash(E.codes(r.atoms, 5)[5].slice().sort().join(','));
const by = {}; all.forEach(r => (by[r.skey] = by[r.skey] || []).push(r));
const paired = Object.keys(by).sort().filter(k => by[k].some(x => x.nucleus === '13C') && by[k].some(x => x.nucleus === '1H'));
let test = paired.filter((_, i) => i % 5 === 0); const testHash = new Set(test.map(k => molHash(by[k][0])));
const rest = all.filter(r => !testHash.has(molHash(r)));
const model = E.train(rest.filter((_, i) => i % 10 !== 0)); E.calibrate(model, rest.filter((_, i) => i % 10 === 0));
console.log('汚し方 欠け ' + MISSRATE + ' 揺れ×' + JIT + ' 偽物 ' + FAKES + '。');
console.log('両方の帰属がある構造 ' + paired.length + '、評価 ' + test.length + '、学習と校正 ' + rest.length + ' 件。MISS=' + MISS + ' K1=' + K1);

// TEACHER=1：予測器を教師（NMRNet++）に替える。valid の件は配布物の予測（5 つのモデルの平均）、train の件は fold の外の値
// （その件を学習に使わなかった 1 つのモデルの値。oof_export.py → build_teacher_train_oof.py、2026-12-02）。
// 評価は、基準の時と同じ評価の構造のうち、¹³C と ¹H の両方に教師の値がある物。
// 幅は、核と結合先（¹³C、C に付く ¹H、それ以外の ¹H）ごとの外れの 68 % 点を、評価に使わない構造（両方に教師の値がある物）から作る。
// PRED=<作業のフォルダからの道。例 student/<学習の名前>/pred.jsonl>：生徒の予測（student_train.py・colab_student.py の pred.jsonl）を使う。幅は、校正の件（part が cal。学習にも途中の確かめにも使っていない）の外れの 68 % 点。
const PRED = process.env.PRED || '', calIds = new Set();
// STUDENT=<重みの名前。1 なら student_rank_v3>：ブラウザ用の生徒（js/student.js と、<作業のフォルダ>/models か ../weights の重み）で、評価の件をその場で予測する。幅は重みの目次に入っている値（校正の件の 68 % 点）。
const STUDENT = process.env.STUDENT ? (() => { const S = require('../js/student.js'), nm = process.env.STUDENT === '1' ? 'student_rank_v3' : process.env.STUDENT, M = [path.join(DATA, 'models'), path.join(__dirname, '../weights')].find(d => fs.existsSync(path.join(d, nm + '.json'))) || path.join(DATA, 'models');
  return { S, model: S.load(JSON.parse(fs.readFileSync(path.join(M, nm + '.json'), 'utf8')), fs.readFileSync(path.join(M, nm + '.bin'))), name: nm }; })() : null;
const TEACHER = STUDENT ? (() => { const m = {}; test.forEach(k => by[k].forEach(r => { const p = STUDENT.S.predict(STUDENT.model, r.symbols, r.bonds), el = r.nucleus === '13C' ? 'C' : 'H', o = {}; r.symbols.forEach((sy, i) => { if (sy === el) o[i] = p.ppm[i]; }); m[r.id] = o; })); return m; })()
  : (process.env.TEACHER === '1' || PRED) ? (() => { const m = {}; (PRED ? [PRED] : ['teacher_nmrnetpp_valid.jsonl', 'teacher_nmrnetpp_train_oof.jsonl']).forEach(f => fs.readFileSync(path.join(DATA, f), 'utf8').trim().split(/\r?\n/).forEach(l => { const o = JSON.parse(l); m[o.id] = o.pred; if (o.part === 'cal') calIds.add(o.id); })); return m; })() : null;
const clsOf = (r, i) => r.nucleus === '13C' ? 'c' : (r.atoms[i].nbr.length && r.atoms[r.atoms[i].nbr[0]].z === 6 ? 'hC' : 'hX');
const tScale = [{}, {}], parityOf = {};
if (TEACHER) {
  const has = k => by[k].some(x => x.nucleus === '13C' && TEACHER[x.id]) && by[k].some(x => x.nucleus === '1H' && TEACHER[x.id]);
  const res = {}, inTest = new Set(test);
  const add = r => { const t = TEACHER[r.id]; if (!t) return; Object.keys(r.shifts).forEach(i => { if (t[i] === undefined) return; const c = clsOf(r, +i); (res[c] = res[c] || []).push(Math.abs(t[i] - r.shifts[i])); }); };
  if (STUDENT) { const sc = STUDENT.model.scale; res.c = [sc.c]; res.hC = [sc.hC]; res.hX = [sc.hX]; }
  else if (PRED) all.filter(r => calIds.has(r.id)).forEach(add);
  else paired.filter(k => !inTest.has(k) && has(k)).forEach(k => by[k].forEach(add));
  Object.keys(res).forEach(c => { const v = res[c].sort((x, y) => x - y); tScale[0][c] = tScale[1][c] = v[Math.floor(v.length * 0.68)]; });
  const before = test.length; test = test.filter(has); test.forEach(k => by[k].forEach(r => { parityOf[r.id] = 0; }));
  console.log((STUDENT ? 'ブラウザ用の生徒で予測する（' + STUDENT.name + '）。' : PRED ? '生徒の予測を使う（' + PRED + '、校正の件 ' + calIds.size + '）。' : '教師の予測を使う。') + '評価 ' + test.length + ' 構造（基準の評価 ' + before + ' のうち）。幅 ' + JSON.stringify(tScale[0]));
}
// 予測の外れ（評価の構造の、値のある原子。組の予測と実測の差）を集める
const errAcc = { '13C': [], '1H': [] };
const errLine = () => ['13C', '1H'].map(n => { const v = errAcc[n].slice().sort((a, b) => a - b); return v.length ? n + ' 平均 ' + (v.reduce((a, b) => a + b, 0) / v.length).toFixed(3) + '・68 % 点 ' + v[Math.floor(v.length * 0.68)].toFixed(3) + '・95 % 点 ' + v[Math.floor(v.length * 0.95)].toFixed(3) + ' ppm（' + v.length + '）' : ''; }).join('　');
let seed = 20261202; const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
const gauss = () => { let u = 0, v = 0; while (!u) u = rnd(); v = rnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); };
const eq = (a, b) => !!a && !!b && a.length === b.length && a.slice().sort().join() === b.slice().sort().join();
const SOLVE = { k: K, maxNodes: 2e6, maxMs: 800 };

function build(r, mol, nuc) {
  const tp = TEACHER && TEACHER[r.id], p = tp ? r.atoms.map((_, i) => tp[i] === undefined ? null : { ppm: tp[i], cls: clsOf(r, i) }) : E.predict(model, nuc, r.atoms), sigOf = {}, signals = [], groups = [], truth = {};
  Object.keys(r.shifts).forEach(i => {
    const key = r.shifts[i].toFixed(3);
    if (!sigOf[key]) { sigOf[key] = { id: (nuc === '1H' ? 'h' : 'c') + signals.length, nucleus: nuc, ppm: r.shifts[i], nH: nuc === '1H' ? 0 : null }; signals.push(sigOf[key]); }
    if (nuc === '1H') sigOf[key].nH++;
  });
  mol.groups.filter(g => g.nucleus === nuc).forEach(g => {
    let pr = p[g.atoms[0] - 1]; const t = [];
    if (tp) { const v = g.atoms.map(a => p[a - 1]).filter(Boolean); pr = v.length ? { ppm: v.reduce((s, x) => s + x.ppm, 0) / v.length, cls: v[0].cls } : null; }
    g.atoms.forEach(a => { const v = r.shifts[a - 1]; if (v !== undefined) { const id = sigOf[v.toFixed(3)].id; if (t.indexOf(id) < 0) t.push(id); } });
    if (!pr || !t.length) return;
    g.atoms.forEach(a => { const v = r.shifts[a - 1]; if (v !== undefined) errAcc[nuc].push(Math.abs(pr.ppm - v)); });
    truth[g.id] = t; groups.push(Object.assign({}, g, { pred: pr.ppm, scale: tp ? tScale[parityOf[r.id]][pr.cls] : E.scaleOf(model, nuc, pr) }));
  });
  return { groups, signals, truth };
}
function part(groups, signals, truth, solver, opts) {
  if (!groups.length) return { costs: [0], truthCost: 0, rank: 1, truncated: false };
  const res = (solver || A).solve(groups, signals, null, Object.assign({}, SOLVE, opts || {}));
  let rank = null;
  res.solutions.some((s, i) => { if (groups.every(g => eq(s.map[g.id], truth[g.id]))) { rank = i + 1; return true; } return false; });
  return { costs: res.solutions.map(s => s.cost), truthCost: rank ? res.solutions[rank - 1].cost : null, rank, truncated: res.stats.truncated };
}
function combined(parts) {
  if (parts.some(p => p.rank === null)) return null;
  const tc = parts.reduce((a, p) => a + p.truthCost, 0);
  let sums = [0];
  parts.forEach(p => { const nx = []; sums.forEach(s => p.costs.forEach(c => nx.push(s + c))); nx.sort((a, b) => a - b); sums = nx.slice(0, K * 4); });
  const better = sums.filter(s => s < tc - 1e-9).length;
  return better + 1 <= K ? better + 1 : null;
}

// 観測を作る（正解から）。noisy：15 % 欠け、δC ±0.15・δH ±0.015 の揺れ、近い交差ピークは 1 つに、偽の交差ピーク
function observe(Cx, Hx, noisy) {
  const hByParent = {}; Hx.groups.forEach(g => { if (g.on === 'C') hByParent[g.parents[0]] = g; });
  const cSig = {}, hSig = {}; Cx.signals.forEach(s => cSig[s.id] = s); Hx.signals.forEach(s => hSig[s.id] = s);
  const peaks = [], peakOf = {}, seen = [], pairs = [];
  let reachable = true;
  Cx.groups.forEach(gc => {
    const gh = hByParent[gc.atoms[0]]; if (!gh || !Hx.truth[gh.id]) return;
    pairs.push({ gc, gh });
    const tc = Cx.truth[gc.id], th = Hx.truth[gh.id];
    if (tc.length !== 1) { reachable = false; return; }
    if (noisy && rnd() < MISSRATE) return;
    th.forEach(hid => {
      const key = tc[0] + '|' + hid;
      if (!peakOf[key]) { peakOf[key] = { id: 'x' + peaks.length, nucleus: 'HSQC', ppm: cSig[tc[0]].ppm + (noisy ? JIT * 0.15 * gauss() : 0), ppm2: hSig[hid].ppm + (noisy ? JIT * 0.015 * gauss() : 0), types: {}, tc: tc[0], th: hid }; peaks.push(peakOf[key]); }
      peakOf[key].types[gc.nH === 2 ? 'neg' : 'pos'] = 1;
    });
    seen.push({ gc, gh, keys: th.map(hid => tc[0] + '|' + hid) });
  });
  const alias = {};
  if (noisy) peaks.forEach((a, i) => { for (let j = 0; j < i; j++) { const b = peaks[j]; if (!alias[b.id] && Math.abs(a.ppm - b.ppm) < 0.5 && Math.abs(a.ppm2 - b.ppm2) < 0.03) { alias[a.id] = b.id; Object.assign(b.types, a.types); break; } } });
  const realPeaks = peaks.filter(p => !alias[p.id]);
  if (noisy && FAKES) { const nFake = Math.floor(seen.length / 10) + (rnd() < 0.5 ? 1 : 0); for (let i = 0; i < nFake; i++) realPeaks.push({ id: 'f' + i, nucleus: 'HSQC', ppm: 10 + 130 * rnd(), ppm2: 0.8 + 6.7 * rnd(), types: rnd() < 0.3 ? { neg: 1 } : { pos: 1 } }); }
  return { pairs, seen, peakOf, alias, realPeaks, reachable, cSig, hSig };
}

// 旧：正解で分ける（exp_joint2.cjs の runHSQC と同じ）
function solveOld(Cx, Hx, ob) {
  const { cSig, hSig } = ob; let reachable = ob.reachable;
  const peakId = key => { const id = ob.peakOf[key].id; return ob.alias[id] || id; };
  const units = [], truthU = {}, inUnitC = {}, inUnitH = {}, usedC = {}, usedHcount = {};
  ob.seen.forEach(({ gc, gh, keys }) => {
    const ids = [...new Set(keys.map(peakId))];
    const id = 'U' + gc.id; truthU[id] = ids;
    units.push({ id, nucleus: 'HSQC', count: 1, pred: gc.pred, scale: gc.scale, pred2: gh.pred, scale2: gh.scale, splitShares: ids.length === 2 ? [1, 1] : (gh.splitShares ? [1, 1] : null) });
    inUnitC[gc.id] = 1; inUnitH[gh.id] = 1; usedC[Cx.truth[gc.id][0]] = 1;
    Hx.truth[gh.id].forEach(hid => usedHcount[hid] = (usedHcount[hid] || 0) + gh.count / Hx.truth[gh.id].length);
    if (ids.length > 2) reachable = false;
  });
  const restC = Cx.groups.filter(g => !inUnitC[g.id]), restH = Hx.groups.filter(g => !inUnitH[g.id]);
  const restCs = Cx.signals.filter(s => !usedC[s.id]);
  restC.forEach(g => Cx.truth[g.id].forEach(id => { if (usedC[id] && restCs.indexOf(cSig[id]) < 0) restCs.push(cSig[id]); }));
  const restHs = Hx.signals.map(s => Object.assign({}, s, { nH: s.nH - (usedHcount[s.id] || 0) })).filter(s => s.nH > 0.01);
  restH.forEach(g => Hx.truth[g.id].forEach(id => { if (!restHs.some(s => s.id === id)) restHs.push(Object.assign({}, hSig[id], { nH: null })); }));
  const pU = part(units, ob.realPeaks.map(p => ({ id: p.id, nucleus: p.nucleus, ppm: p.ppm, ppm2: p.ppm2 })), truthU), pC = part(restC, restCs, Cx.truth), pH = part(restH, restHs, Hx.truth);
  return { reachable, rank: combined([pU, pC, pH]), trunc: pU.truncated || pC.truncated || pH.truncated };
}

// 新：正解を使わない
function solveNew(Cx, Hx, ob, edited) {
  const nearest = (sigs, v, w) => { let best = null, bd = w; sigs.forEach(s => { const d = Math.abs(s.ppm - v); if (d <= bd) { bd = d; best = s.id; } }); return best; };
  const cOf = {}, hOf = {}, peakIds = {};
  ob.realPeaks.forEach(p => { cOf[p.id] = nearest(Cx.signals, p.ppm, WC); hOf[p.id] = nearest(Hx.signals, p.ppm2, WH); peakIds[p.id] = 1; });
  if (LINK === 'oracle') ob.realPeaks.forEach(p => { if (p.tc) { cOf[p.id] = p.tc; hOf[p.id] = p.th; } });   // 切り分け用：つなぎだけ正解
  if (LINK === 'dp') {   // δC の順を保つ対応づけ（交差ピークの列と ¹³C の信号の列を、並びを崩さずに合わせる。同じ信号に複数の交差ピークは可）
    const P = ob.realPeaks.slice().sort((a, b) => a.ppm - b.ppm), S = Cx.signals.slice().sort((a, b) => a.ppm - b.ppm), SIG = 0.2, SKIP_P = 3, SKIP_S = 0.3;
    const m = (i, j) => { const d = Math.abs(P[i].ppm - S[j].ppm); return d > WC ? Infinity : d * d / (2 * SIG * SIG); };
    let F = [new Map([[-1, { c: 0, path: [] }]])];
    for (let i = 0; i < P.length; i++) {
      const nx = new Map(), put = (j, c, path) => { const o = nx.get(j); if (!o || o.c > c) nx.set(j, { c, path }); };
      F[i].forEach((v, j) => {
        put(j, v.c + SKIP_P, v.path.concat([null]));
        for (let j2 = Math.max(j, 0); j2 < S.length; j2++) { const c = m(i, j2); if (c === Infinity) { if (S[j2].ppm > P[i].ppm + WC) break; continue; } put(j2, v.c + c + (j2 > j ? SKIP_S * (j2 - j - 1) : 0), v.path.concat([j2])); }
      });
      F.push(nx);
    }
    let best = null; F[P.length].forEach((v, j) => { const c = v.c + SKIP_S * (S.length - 1 - j); if (!best || best.c > c) best = { c, path: v.path }; });
    P.forEach((p, i) => { cOf[p.id] = best.path[i] == null ? null : S[best.path[i]].id; });
  }
  const unitOfC = {}, unitH = {};
  ob.pairs.forEach(({ gc, gh }) => { unitOfC[gc.id] = gh; unitH[gh.id] = 1; });
  // 炭素の側の問題
  const sig1 = ob.realPeaks.map(p => {
    const t = Object.keys(p.types), allowed = !edited ? [1, 2, 3] : t.length !== 1 ? [1, 2, 3] : t[0] === 'neg' ? [2] : [1, 3];
    return { id: p.id, nucleus: 'X', ppm: p.ppm, ppm2: p.ppm2, cHallowed: allowed };
  }).concat(Cx.signals.map(s => { const linked = Object.keys(cOf).some(x => cOf[x] === s.id); return { id: s.id, nucleus: linked ? 'L' : 'B', ppm: s.ppm, optional: linked }; }));
  // CH の単位：交差ピーク（X）か、交差ピークにつながらなかった ¹³C の信号（B）。H の無い炭素：B か、つながった信号（L、重なり）
  const g1 = Cx.groups.map(g => {
    const gh = unitOfC[g.id];
    if (gh) return { id: g.id, nuclei: UNITS_ON, count: 1, pred: g.pred, scale: g.scale, pred2: gh.pred, scale2: gh.scale, nH: g.nH, splitShares: gh.splitShares ? [1, 1] : null };
    return { id: g.id, nuclei: ['B', 'L'], count: 1, pred: g.pred, scale: g.scale, nH: 0 };   // H の無い炭素、または H に値の無い炭素：交差ピークには入らない
  });
  const r1 = AX.solve(g1, sig1, null, Object.assign({}, SOLVE, { k: K1, missPen: MISS, hsqcSplit: 0.4, emptyBound: BOUND }));
  let trunc = r1.stats.truncated, inP1 = false;
  const cache = {}, cands = {};
  const hGroupsFree = Hx.groups.filter(g => !unitH[g.id]);
  r1.solutions.forEach(s => {
    const cmap = {}, hmap = {}, consumed = {}, resid = hGroupsFree.slice();
    Cx.groups.forEach(g => {
      const ids = s.map[g.id] || [], gh = unitOfC[g.id];
      const px = ids.filter(id => peakIds[id]);
      cmap[g.id] = [...new Set(ids.map(id => peakIds[id] ? (cOf[id] || '?' + id) : id))];
      if (!gh) return;
      if (!px.length) { resid.push(gh); return; }   // 交差ピークが無かった CH：H は残りの問題へ
      hmap[gh.id] = [...new Set(px.map(id => hOf[id] || '?' + id))];
      px.forEach(id => { const h = hOf[id]; if (h) consumed[h] = (consumed[h] || 0) + gh.count / px.length; });
    });
    if (!inP1 && Cx.groups.every(g => eq(cmap[g.id], Cx.truth[g.id])) && Object.keys(hmap).every(id => eq(hmap[id], Hx.truth[id]))) inP1 = true;
    let over = 0;
    const sig2 = Hx.signals.map(x => { const left = x.nH - (consumed[x.id] || 0); if (left < -0.01) over += -left; return Object.assign({}, x, { nH: left }); }).filter(x => x.nH > 0.01);
    const key = resid.map(g => g.id).sort().join(',') + '|' + sig2.map(x => x.id + ':' + x.nH.toFixed(2)).join(',');
    if (!cache[key]) {
      if (!resid.length) cache[key] = { sols: [{ cost: sig2.length * A.DEFAULTS.emptyPen, map: {} }] };
      else { const r2 = A.solve(resid, sig2, null, Object.assign({}, SOLVE, { maxMs: 300 })); if (r2.stats.truncated) trunc = true; cache[key] = { sols: r2.solutions }; }
    }
    cache[key].sols.forEach(s2 => {
      const cost = s.cost + over * A.DEFAULTS.intPen + s2.cost, full = Object.assign({}, hmap, s2.map);
      const k2 = Cx.groups.map(g => cmap[g.id].slice().sort().join('+')).join('|') + '#' + Hx.groups.map(g => (full[g.id] || []).slice().sort().join('+')).join('|');
      if (!cands[k2] || cands[k2].cost > cost) cands[k2] = { cost, ok: Cx.groups.every(g => eq(cmap[g.id], Cx.truth[g.id])) && Hx.groups.every(g => eq(full[g.id] || [], Hx.truth[g.id])) };
    });
  });
  const list = Object.keys(cands).map(k => cands[k]).sort((a, b) => a.cost - b.cost);
  let rank = null, any = false;
  list.some((c, i) => { if (c.ok) { any = true; if (i < K) rank = i + 1; return true; } return false; });
  return { rank, trunc, inP1, any, n: list.length };
}

// 新 2：つながない。CH の単位の選択肢を「¹³C の信号 c ＋ ¹H の信号 h（＋それを支える交差ピーク x）」にして、分子全体を 1 つの問題で解く。
//   交差ピークが支える組（c・h が x の座標の近く）は、座標のずれの点だけ。支えが無い組は MISS。交差ピークは「説明されるべき信号」（誰も使わなければ FAKE）。
//   CH₂ の 2 本は、同じ c につながる 2 つの交差ピーク。積分は CH の H も含めて ¹H の信号の側で数える。
const SC = 0.2, SH = 0.02, FAKE = process.env.FAKE != null ? +process.env.FAKE : 3, UOPT = +process.env.UOPT || 20, EVID = process.env.EVID !== '0', KP = +process.env.KP || (EVID ? 30 : 90);
// 選択肢で信号を共有しない組の集まり（成分）に分けて別々に解き、上位の案を点の和で組み合わせる（成分どうしは独立なので、組み合わせた上位は厳密）
const COMP = process.env.COMP === '1', OPTW = +process.env.OPTW || 0, BB = require('./lib_exp/assign_bb.js'), PS = process.env.SOLVER === 'dfs' ? AX : BB, PMS = +process.env.PMS || 2400;
function solveComponents(groups, signals, opts) {
  const O = AX._opt(opts), par = {}, find = x => par[x] === x ? x : (par[x] = find(par[x])), owner = {};
  const usableG = groups.filter(g => isFinite(g.pred) && g.scale > 0);
  usableG.forEach(g => {
    par[g.id] = g.id;
    AX._options(g, signals, O, {}, {}).list.forEach(o => o.put.forEach(p => { if (owner[p[0]] === undefined) owner[p[0]] = g.id; else par[find(g.id)] = find(owner[p[0]]); }));
  });
  const comps = {}; usableG.forEach(g => (comps[find(g.id)] = comps[find(g.id)] || []).push(g));
  let cur = [{ cost: 0, map: {} }], truncated = false, nodes = 0; const t = Date.now();
  Object.keys(comps).forEach(c => {
    const gs = comps[c], ids = {}; gs.forEach(g => AX._options(g, signals, O, {}, {}).list.forEach(o => o.put.forEach(p => ids[p[0]] = 1)));
    const r = PS.solve(gs, signals.filter(s => ids[s.id]), null, opts);
    if (r.stats.truncated) truncated = true; nodes += r.stats.nodes;
    const nx = []; cur.forEach(a => r.solutions.forEach(b => nx.push({ cost: a.cost + b.cost, a, b })));
    nx.sort((x, y) => x.cost - y.cost);
    cur = nx.slice(0, opts.k).map(x => ({ cost: x.cost, map: Object.assign({}, x.a.map, x.b.map) }));
  });
  return { solutions: cur, stats: { truncated, nodes, ms: Date.now() - t, cutOptions: 0, nComp: Object.keys(comps).length } };
}
function solvePair(Cx, Hx, ob, edited, budget) {
  const O = AX.DEFAULTS, sc = (g, s) => A.shiftCost(g.pred, s.ppm, g.scale, O.nu);
  const unitOfC = {}, unitH = {};
  ob.pairs.forEach(({ gc, gh }) => { unitOfC[gc.id] = gh; unitH[gh.id] = 1; });
  const near = ob.realPeaks.map(p => ({ p, cs: Cx.signals.filter(s => Math.abs(s.ppm - p.ppm) <= WC), hs: Hx.signals.filter(s => Math.abs(s.ppm - p.ppm2) <= WH),
    types: Object.keys(p.types) }));
  const link = (p, c, h) => Math.pow((p.ppm - c.ppm) / SC, 2) / 2 + Math.pow((p.ppm2 - h.ppm) / SH, 2) / 2;
  const signals = Cx.signals.map(s => ({ id: s.id, nucleus: '13C', ppm: s.ppm }))
    .concat(Hx.signals.map(s => ({ id: s.id, nucleus: '1H', ppm: s.ppm, nH: s.nH })))
    .concat(ob.realPeaks.map(p => ({ id: p.id, nucleus: 'X', ppm: p.ppm, emptyPen: FAKE, evidence: EVID })));
  const groups = Cx.groups.map(g => {
    const gh = unitOfC[g.id];
    if (!gh) return { id: g.id, nucleus: '13C', count: 1, pred: g.pred, scale: g.scale };
    const list = [], cC = {}, cH = {};
    Cx.signals.forEach(c => cC[c.id] = sc(g, c)); Hx.signals.forEach(h => cH[h.id] = sc(gh, h));
    const typeOk = n => !edited || n.types.length !== 1 || (n.types[0] === 'neg') === (g.nH === 2);
    const sup = [];   // 交差ピークが支える (c, h)
    near.forEach(n => { const tp = typeOk(n) ? 0 : O.typePen; n.cs.forEach(c => n.hs.forEach(h => sup.push({ x: n.p, c, h, tp, cost: cC[c.id] + cH[h.id] + link(n.p, c, h) + tp }))); });
    sup.forEach(a => list.push({ cost: a.cost, put: [[a.c.id, 1], [a.h.id, gh.count], [a.x.id, 1]] }));
    if (gh.splitShares) for (let i = 0; i < sup.length; i++) for (let j = i + 1; j < sup.length; j++) {
      const a = sup[i], b = sup[j]; if (a.c !== b.c || a.h === b.h || a.x === b.x) continue;
      list.push({ cost: cC[a.c.id] + cH[a.h.id] + cH[b.h.id] + link(a.x, a.c, a.h) + link(b.x, b.c, b.h) + O.splitPen + a.tp + b.tp,
        put: [[a.c.id, 1], [a.h.id, gh.count / 2], [b.h.id, gh.count / 2], [a.x.id, 1], [b.x.id, 1]] });
    }
    const bare = []; Cx.signals.forEach(c => Hx.signals.forEach(h => bare.push({ cost: cC[c.id] + cH[h.id] + MISS, put: [[c.id, 1], [h.id, gh.count]] })));
    bare.sort((a, b) => a.cost - b.cost); bare.slice(0, 8).forEach(o => list.push(o));
    return { id: g.id, nucleus: 'U', count: 1, pred: g.pred, scale: g.scale, splitShares: gh.splitShares, optionList: list };
  }).concat(Hx.groups.filter(g => !unitH[g.id]));
  const r = COMP ? solveComponents(groups, signals, { k: KP, maxOptions: UOPT, emptyBound: BOUND, optWindow: OPTW, maxNodes: 2e6, maxMs: 800 })
    : PS.solve(groups, signals, null, Object.assign({}, SOLVE, budget || { maxMs: PMS, maxNodes: 6e6 }, { k: KP, maxOptions: UOPT, emptyBound: BOUND, optWindow: OPTW }));
  const isC = {}, isH = {}; Cx.signals.forEach(s => isC[s.id] = 1); Hx.signals.forEach(s => isH[s.id] = 1);
  const seen = {}; let rank = null, n = 0, any = false;
  r.solutions.some(s => {
    const cm = {}, hm = {};
    Cx.groups.forEach(g => { cm[g.id] = (s.map[g.id] || []).filter(id => isC[id]); const gh = unitOfC[g.id]; if (gh) hm[gh.id] = (s.map[g.id] || []).filter(id => isH[id]); });
    Hx.groups.forEach(g => { if (!unitH[g.id]) hm[g.id] = s.map[g.id] || []; });
    const key = Cx.groups.map(g => cm[g.id].slice().sort().join('+')).join('|') + '#' + Hx.groups.map(g => (hm[g.id] || []).slice().sort().join('+')).join('|');
    if (seen[key]) return false; seen[key] = 1; n++;
    if (Cx.groups.every(g => eq(cm[g.id], Cx.truth[g.id])) && Hx.groups.every(g => eq(hm[g.id] || [], Hx.truth[g.id]))) { any = true; if (n <= K) rank = n; return true; }
    return false;
  });
  return { rank, trunc: r.stats.truncated, any, n, nodes: r.stats.nodes, ms: r.stats.ms, cut: r.stats.cutOptions };
}

if (LIMIT) test = test.slice(0, LIMIT);
const rows = [];
test.forEach((k, n) => {
  const rc = by[k].filter(x => x.nucleus === '13C' && (!TEACHER || TEACHER[x.id]))[0], rh = by[k].filter(x => x.nucleus === '1H' && (!TEACHER || TEACHER[x.id]))[0];
  const mol = G.analyzeGraph(rc.symbols, rc.bonds), Cx = build(rc, mol, '13C'), Hx = build(rh, mol, '1H');
  if (!Cx.groups.length || !Hx.groups.length || (BIG && Cx.groups.length <= 10)) return;
  const obI = observe(Cx, Hx, false), obN = observe(Cx, Hx, true), none = { rank: null, trunc: false };
  const pc = ONLY ? none : part(Cx.groups, Cx.signals, Cx.truth), ph = ONLY ? none : part(Hx.groups, Hx.signals, Hx.truth);
  const row = { key: rc.id, nC: Cx.groups.length, nH: Hx.groups.length, A: ONLY ? null : combined([pc, ph]),
    oldI: ONLY ? none : solveOld(Cx, Hx, obI), oldN: solveOld(Cx, Hx, obN), newI: ONLY ? none : solveNew(Cx, Hx, obI, false), newN: ONLY ? none : solveNew(Cx, Hx, obN, false) };
  if (EDITED) row.newNe = ONLY ? none : solveNew(Cx, Hx, obN, true);
  row.pairI = QUICK ? none : solvePair(Cx, Hx, obI, false); row.pairN = solvePair(Cx, Hx, obN, false); if (EDITED) row.pairNe = solvePair(Cx, Hx, obN, true);
  rows.push(row);
  if (n % 200 === 199) console.log('  ' + (n + 1) + ' 件 ' + ((Date.now() - t0) / 1000).toFixed(0) + ' s');
});
const pct = (rs, f) => (100 * rs.filter(f).length / rs.length).toFixed(1);
const le = (v, m) => v != null && v <= m;
function report(name, rs) {
  if (!rs.length) return;
  console.log('--- ' + name + '（' + rs.length + ' 分子）全体の 1 位／5 位まで／30 位まで ｜ 打ち切り');
  const line = (label, f, tr) => console.log('  ' + label.padEnd(26) + pct(rs, x => le(f(x), 1)) + ' ／ ' + pct(rs, x => le(f(x), 5)) + ' ／ ' + pct(rs, x => le(f(x), 30)) + ' % ｜ ' + (tr ? pct(rs, tr) + ' %' : ''));
  line('1D だけ', x => x.A);
  line('旧（正解で分ける）理想', x => x.oldI.rank, x => x.oldI.trunc);
  line('新（正解を使わない）理想', x => x.newI.rank, x => x.newI.trunc);
  line('旧（正解で分ける）汚した', x => x.oldN.rank, x => x.oldN.trunc);
  line('新（正解を使わない）汚した', x => x.newN.rank, x => x.newN.trunc);
  if (EDITED) line('新・汚した＋位相つき HSQC', x => x.newNe.rank, x => x.newNe.trunc);
  line('組の形（正解を使わない）理想', x => x.pairI.rank, x => x.pairI.trunc);
  line('組の形（正解を使わない）汚した', x => x.pairN.rank, x => x.pairN.trunc);
  if (EDITED) line('組の形・汚した＋位相つき HSQC', x => x.pairNe.rank, x => x.pairNe.trunc);
  console.log('  （組の形・汚した：保った案のどこかに正解 ' + pct(rs, x => x.pairN.any) + ' %、時間の中央 ' + rs.map(x => x.pairN.ms).sort((a, b) => a - b)[rs.length >> 1] + ' ms）');
  console.log('  つなぎ方 ' + LINK + '（新・汚した：炭素の側の上位 ' + K1 + ' 案に正解 ' + pct(rs, x => x.newN.inP1) + ' %、全体の案のどこかに正解 ' + pct(rs, x => x.newN.any) + ' %。旧で届かない ' + pct(rs, x => !x.oldN.reachable) + ' %）');
}
report('全部', rows);
report('炭素の組が 10 以下', rows.filter(x => x.nC <= 10));
report('炭素の組が 11 以上', rows.filter(x => x.nC > 10));
if (OUT) { fs.mkdirSync(path.dirname(OUT), { recursive: true }); fs.writeFileSync(OUT, JSON.stringify({ made: new Date().toISOString(), lineage: 'sa', hfill: true, K, K1, MISS, WC, WH, solve: SOLVE, test: test.length, rows })); console.log('書いた ' + OUT); }
console.log('予測の外れ（評価の構造）：' + errLine());
console.log('全体 ' + ((Date.now() - t0) / 1000).toFixed(1) + ' s');
