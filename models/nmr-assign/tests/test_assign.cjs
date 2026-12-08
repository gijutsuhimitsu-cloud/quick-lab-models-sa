// SPDX-License-Identifier: MIT
// 帰属の探索の検算。node tests/test_assign.cjs
// ① 乱数で作った小さな問題で、総当たり（この検算の中で別に書いた計算）と上位の案の点が一致するか。
// ② 固定・除外・不純物の印・打ち切りの印・まとめの働き。
// ここの ppm と予測値は探索を試すための作り物で、実測でも文献値でもない。
const A = require('../js/assign.js');
let fail = 0;
const ok = (name, cond, info) => { if (!cond) fail++; console.log((cond ? 'ok   ' : 'NG   ') + name + (cond ? '' : '  ' + (info || ''))); };
const D = A.DEFAULTS;

// 再現できる乱数
let seed = 12345;
const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;

// 総当たり：lib とは別に書いた点の計算
function brute(groups, signals, K) {
  const sc = (g, s) => { const z = (s.ppm - g.pred) / g.scale; return (D.nu + 1) / 2 * Math.log(1 + z * z / D.nu) + ((s.mult && g.mult && s.mult !== 'm' && g.mult !== 'm' && s.mult !== 'br' && g.mult !== 'br' && s.mult !== g.mult) ? D.multPen : 0); };
  const optsOf = g => {
    const us = signals.filter(s => s.nucleus === g.nucleus), o = [];
    us.forEach(s => o.push({ c: sc(g, s), put: [[s.id, g.count]] }));
    if (g.splitShares) for (let i = 0; i < us.length; i++) for (let j = i + 1; j < us.length; j++) {
      const z1 = (us[i].ppm - g.pred) / g.scale, z2 = (us[j].ppm - g.pred) / g.scale, f = z => (D.nu + 1) / 2 * Math.log(1 + z * z / D.nu);
      o.push({ c: f(z1) + f(z2) + D.splitPen, put: [[us[i].id, g.splitShares[0]], [us[j].id, g.splitShares[1]]] });
    }
    o.push({ c: g.exchangeable ? D.unobsExchPen : D.unobsPen, put: [] });
    return o;
  };
  const all = groups.map(optsOf), costs = [];
  const idx = new Array(groups.length).fill(0);
  for (;;) {
    let c = 0; const load = {}; signals.forEach(s => load[s.id] = { h: 0, n: 0 });
    idx.forEach((k, gi) => { const o = all[gi][k]; c += o.c; o.put.forEach(p => { load[p[0]].h += p[1]; load[p[0]].n++; }); });
    signals.forEach(s => { const L = load[s.id];
      if (s.ignore) c += D.impurityUsePen * L.n;
      else if (s.nH != null) c += D.intPen * Math.abs(L.h - s.nH);
      else c += (L.n > 1 ? D.overlapPen * (L.n - 1) : 0) + (L.n === 0 ? D.emptyPen : 0); });
    costs.push(c);
    let p = 0; while (p < idx.length && ++idx[p] === all[p].length) idx[p++] = 0;
    if (p === idx.length) break;
  }
  return costs.sort((a, b) => a - b).slice(0, K);
}

// ① 総当たりとの突き合わせ（¹³C 型：積分なし、¹H 型：積分あり・分かれる組あり）
let worstDiff = 0, cases = 0;
for (let t = 0; t < 60; t++) {
  const isH = t % 2 === 1, nuc = isH ? '1H' : '13C', nG = 3 + Math.floor(rnd() * 3), nS = 2 + Math.floor(rnd() * 4);
  const mults = ['s', 'd', 't', 'q', 'm'];
  const groups = [], signals = [];
  for (let i = 0; i < nG; i++) {
    const count = isH ? 1 + Math.floor(rnd() * 3) : 1 + Math.floor(rnd() * 2);
    groups.push({ id: 'g' + i, nucleus: nuc, count, pred: isH ? rnd() * 8 : rnd() * 180, scale: isH ? 0.25 : 2.5,
      mult: isH ? mults[Math.floor(rnd() * 5)] : null, exchangeable: isH && rnd() < 0.15,
      splitShares: count === 2 && rnd() < 0.6 ? [1, 1] : null });
  }
  for (let j = 0; j < nS; j++) signals.push({ id: 's' + j, nucleus: nuc, ppm: isH ? rnd() * 8 : rnd() * 180,
    nH: isH && rnd() < 0.8 ? 1 + Math.floor(rnd() * 3) : null, mult: isH ? mults[Math.floor(rnd() * 5)] : null, ignore: rnd() < 0.1 });
  const K = 12, want = brute(groups, signals, K);
  const got = A.solve(groups, signals, null, { k: K, maxOptions: 1000, maxNodes: 5e6, maxMs: 60000 });
  const g = got.solutions.map(s => s.cost);
  let d = g.length === want.length ? 0 : 99;
  for (let i = 0; i < Math.min(g.length, want.length); i++) d = Math.max(d, Math.abs(g[i] - want[i]));
  worstDiff = Math.max(worstDiff, d); cases++;
  if (d > 1e-9 || got.stats.truncated) { ok('総当たりと一致 #' + t, false, 'diff=' + d + ' truncated=' + got.stats.truncated); }
}
ok('総当たりと上位 12 案の点が一致（' + cases + ' 題、最大の差 ' + worstDiff.toExponential(1) + '）', worstDiff <= 1e-9);

// ② 働きの確かめ（¹³C 型の 4 組・4 信号。予測は作り物）
const G4 = [
  { id: 'Ca', nucleus: '13C', count: 1, pred: 170, scale: 2.5 },
  { id: 'Cb', nucleus: '13C', count: 1, pred: 60, scale: 2.5 },
  { id: 'Cc', nucleus: '13C', count: 1, pred: 21, scale: 2.5 },
  { id: 'Cd', nucleus: '13C', count: 1, pred: 14.5, scale: 2.5 }];
const S4 = [171.1, 60.4, 21.0, 14.2].map((p, i) => ({ id: 'p' + (i + 1), nucleus: '13C', ppm: p }));
let r = A.solve(G4, S4);
ok('1 位は予測の近い順の対応', JSON.stringify(r.solutions[0].map) === JSON.stringify({ Ca: ['p1'], Cb: ['p2'], Cc: ['p3'], Cd: ['p4'] }), JSON.stringify(r.solutions[0].map));
ok('案は点の小さい順', r.solutions.every((s, i) => i === 0 || s.cost >= r.solutions[i - 1].cost));
ok('2 位は近い 2 本（Cc と Cd）の入れ替え', JSON.stringify(r.solutions[1].map.Cc) === '["p4"]' && JSON.stringify(r.solutions[1].map.Cd) === '["p3"]', JSON.stringify(r.solutions[1].map));
ok('同じ案が重ならない', new Set(r.solutions.map(s => JSON.stringify(s.map))).size === r.solutions.length);
ok('打ち切りなし', r.stats.truncated === false && r.stats.cutOptions === 0);

let sum = A.summarize(r.solutions, 6);   // 1 位から点の差 6 以内の案（入れ替えの案は約 4.9）
ok('まとめ：Ca と Cb は決まっている、Cc と Cd は変わる', 'Ca' in sum.stable && 'Cb' in sum.stable && 'Cc' in sum.varying && 'Cd' in sum.varying, JSON.stringify(sum));
let loc = A.localCandidates(r.solutions, 'p3');
ok('信号 p3 の局所の候補は Cc が先、Cd が次', loc[0].group === 'Cc' && loc[1].group === 'Cd', JSON.stringify(loc.slice(0, 3)));

// 固定：Cc を p4 に固定すると、どの案でも Cc は p4
r = A.solve(G4, S4, { fixed: { Cc: ['p4'] } });
ok('固定が全部の案で守られる', r.solutions.length > 0 && r.solutions.every(s => JSON.stringify(s.map.Cc) === '["p4"]'));
// 除外：Cd と p4 の対応を除くと、どの案にも出ない
r = A.solve(G4, S4, { excluded: [['Cd', 'p4']] });
ok('除外が全部の案で守られる', r.solutions.every(s => s.map.Cd.indexOf('p4') < 0));
// 「観測されない」に固定
r = A.solve(G4, S4, { fixed: { Ca: [] } });
ok('観測されないに固定', r.solutions.every(s => s.map.Ca.length === 0));
// 両立しない固定（無い信号）→ 案は 0、どの組が原因かを返す
r = A.solve(G4, S4, { fixed: { Ca: ['zz'] } });
ok('満たせない固定は、案 0 と原因の組を返す', r.solutions.length === 0 && r.stats.infeasible[0] === 'Ca');

// 不純物の印を付けた余分な信号には、1 位では割り当てない
const S5 = S4.concat([{ id: 'x', nucleus: '13C', ppm: 77.0, ignore: true }]);
r = A.solve(G4, S5);
ok('不純物・溶媒の印の信号は 1 位で使わない', Object.values(r.solutions[0].map).every(v => v.indexOf('x') < 0));
// 印の無い余分な信号があると、1 位の点が emptyPen だけ悪くなる（無理に割り当てない）
const base = A.solve(G4, S4).solutions[0].cost;
r = A.solve(G4, S4.concat([{ id: 'y', nucleus: '13C', ppm: 77.0 }]));
ok('余分な信号は未割当のまま残す', Object.values(r.solutions[0].map).every(v => v.indexOf('y') < 0) && Math.abs(r.solutions[0].cost - base - D.emptyPen) < 1e-9);
// 予測の無い組は探索から外して、id を返す
r = A.solve(G4.concat([{ id: 'Ce', nucleus: '13C', count: 1, pred: NaN, scale: 2.5 }]), S4);
ok('予測の無い組は skipped に出す', r.stats.skipped[0] === 'Ce' && !('Ce' in r.solutions[0].map));

// ¹H：CH2 が 2 本の 1H に分かれる場合を、積分で拾う（予測は作り物）
const GH = [
  { id: 'H1', nucleus: '1H', count: 3, pred: 1.2, scale: 0.25, mult: 'd' },
  { id: 'H2', nucleus: '1H', count: 2, pred: 2.9, scale: 0.25, mult: 'm', splitShares: [1, 1] },
  { id: 'H3', nucleus: '1H', count: 1, pred: 4.1, scale: 0.25, mult: 'm' }];
const SH = [{ id: 'a', ppm: 1.22, nH: 3, mult: 'd' }, { id: 'b', ppm: 2.75, nH: 1, mult: 'dd' }, { id: 'c', ppm: 3.05, nH: 1, mult: 'dd' }, { id: 'd', ppm: 4.15, nH: 1, mult: 'm' }]
  .map(s => Object.assign({ nucleus: '1H' }, s));
r = A.solve(GH, SH);
ok('CH2 が 1H ＋ 1H の 2 本に入る', JSON.stringify(r.solutions[0].map.H2.slice().sort()) === '["b","c"]', JSON.stringify(r.solutions[0].map));

// 打ち切り：上限を小さくすると truncated が立つ
const GB = [], SB = [];
for (let i = 0; i < 14; i++) { GB.push({ id: 'g' + i, nucleus: '13C', count: 1, pred: 120 + i * 0.3, scale: 2.5 }); SB.push({ id: 's' + i, nucleus: '13C', ppm: 120.1 + i * 0.3 }); }
r = A.solve(GB, SB, null, { maxNodes: 300 });   // 2026-12-02：空の信号の下限を入れて 919 手で終わるようになったので、上限を 2000 から 300 に
ok('上限に当たったら truncated を立てる', r.stats.truncated === true && r.solutions.length > 0);
const t0 = Date.now(); r = A.solve(GB, SB);
console.log('     近い 14 本の ¹³C：' + r.stats.nodes + ' 手、' + (Date.now() - t0) + ' ms、打ち切り ' + r.stats.truncated + '、切った選択肢 ' + r.stats.cutOptions);

// 2026-12-02：組ごとの余裕（margins）、forbid、証拠の信号、HSQC の組み立て、DEPT の入力
{
  const g2 = [{ id: 'a', nucleus: '13C', count: 1, pred: 20, scale: 1 }, { id: 'b', nucleus: '13C', count: 1, pred: 21, scale: 1 }, { id: 'c', nucleus: '13C', count: 1, pred: 170, scale: 1 }];
  const s2 = [{ id: 's1', nucleus: '13C', ppm: 20.4 }, { id: 's2', nucleus: '13C', ppm: 20.6 }, { id: 's3', nucleus: '13C', ppm: 170.2 }];
  const all = A.solve(g2, s2, null, { k: 50 }), m = A.margins(g2, s2, null, { cap: 8 });
  const alt = id => { const top = all.solutions[0].map[id].join(); const o = all.solutions.filter(x => x.map[id].join() !== top)[0]; return o ? o.cost - all.solutions[0].cost : Infinity; };
  ok('margins：その組だけ別の帰属にした時の点の差が、全部の案から数えた値と合う', ['a', 'b', 'c'].every(id => { const want = alt(id), got = m.margin[id]; return want >= 8 ? got === Infinity : Math.abs(want - got) < 1e-9; }), JSON.stringify(m.margin));
  ok('margins：迷う組（a・b）は小さく、離れた組（c）は大きい', m.margin.a < 2 && m.margin.b < 2 && m.margin.c > 4, JSON.stringify(m.margin));
  const f = A.solve(g2, s2, { forbid: { a: all.solutions[0].map.a } }, { k: 5 });
  ok('forbid：その組の、ちょうどその帰属だけを外す', f.solutions.every(x => x.map.a.join() !== all.solutions[0].map.a.join()) && f.solutions.length > 0);
  ok('deptAllowed：上向き・下向き・見えなかった', JSON.stringify([A.deptAllowed('up'), A.deptAllowed('down'), A.deptAllowed('none'), A.deptAllowed('quaternary')]) === '[[1,3],[2],null,[0]]');
}
{
  const HS = require('../js/hsqc.js');
  // CH（C1–H1）、CH₃（C2–H2）、H の無い炭素（C3）、OH（H9）。交差ピークは 2 つ。近い ¹³C の信号 2 本（30.0・31.0。予測はどちらも 30.5 で区別できない）を、H の側で見分ける
  const cg = [{ id: 'C1', nucleus: '13C', atoms: [1], count: 1, nH: 1, pred: 30.5, scale: 1.5 }, { id: 'C2', nucleus: '13C', atoms: [2], count: 1, nH: 3, pred: 30.5, scale: 1.5 }, { id: 'C3', nucleus: '13C', atoms: [3], count: 1, nH: 0, pred: 140, scale: 2 }];
  const hg = [{ id: 'H1', nucleus: '1H', atoms: [4], count: 1, on: 'C', parents: [1], pred: 3.6, scale: 0.2 }, { id: 'H2', nucleus: '1H', atoms: [5, 6, 7], count: 3, on: 'C', parents: [2], pred: 1.1, scale: 0.2 }, { id: 'H9', nucleus: '1H', atoms: [8], count: 1, on: 'O', parents: [9], pred: 2.5, scale: 0.6, exchangeable: true }];
  const cs = [{ id: 'c1', ppm: 30.0 }, { id: 'c2', ppm: 31.0 }, { id: 'c3', ppm: 141 }], hs = [{ id: 'h1', ppm: 3.55, nH: 1 }, { id: 'h2', ppm: 1.15, nH: 3 }, { id: 'h3', ppm: 2.2, nH: 1 }];
  const pr = HS.build(cg, hg, cs, hs, [{ id: 'x1', c: 30.95, h: 3.55 }, { id: 'x2', c: 30.05, h: 1.15 }]);
  const r2 = A.solve(pr.groups, pr.signals, null, { k: 30, maxOptions: 20 }), sp = pr.split(r2.solutions[0].map);
  ok('HSQC：近い ¹³C の 2 本を、交差ピークの H の側で正しく分ける', sp.c.C1.join() === 'c2' && sp.c.C2.join() === 'c1' && sp.h.H1.join() === 'h1' && sp.h.H2.join() === 'h2' && sp.c.C3.join() === 'c3' && sp.h.H9.join() === 'h3', JSON.stringify(sp));
  const keys = r2.solutions.map(x => { const q = pr.split(x.map); return JSON.stringify([q.c, q.h]); });
  ok('HSQC：交差ピークだけが違う案は 1 つにまとまる（上位の案は互いに違う帰属）', new Set(keys).size === keys.length, keys.length + ' 案');
  const mm = A.margins(pr.groups, pr.signals, null, { maxOptions: 20 });
  ok('HSQC：交差ピークで決まる組の余裕が大きい', mm.margin.C1 > 4 && mm.margin.C2 > 4, JSON.stringify(mm.margin));
}

console.log(fail ? '\n失敗 ' + fail + ' 件' : '\n全部合った');
process.exit(fail ? 1 : 0);
