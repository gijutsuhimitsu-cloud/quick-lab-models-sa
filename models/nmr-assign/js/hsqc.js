// SPDX-License-Identifier: MIT
// © 技術の秘密
// NMR 帰属：HSQC の交差ピークがある時の問題の組み立て（2026-12-02）。解くのは lib/assign.js（solve・margins）。
// ブラウザでは window.NMRHsqc（先に NMRAssign を読む）、node では require。
//
// 形：交差ピークを 1D の信号に先につながない。H の付いた炭素とその H を 1 つの「単位」にして、単位の選択肢を
//   「¹³C の信号 c ＋ ¹H の信号 h（＋それを支える交差ピーク x）」にする。交差ピークは証拠の信号（evidence）で、誰も使わなければ fakePen。
//   ・交差ピークが支える (c, h)：c・h が x の座標の近く（±wC・±wH）。点は、予測との差（c と h）＋座標のずれ。
//   ・支えの無い (c, h)：予測との差＋ missPen（交差ピークが見えていない炭素）。点の良い bareKeep 個だけ残す。
//   ・CH₂ の 2 本（組に splitShares がある時）：同じ c につながる 2 つの交差ピーク。
//   H の付かない炭素・値の対が無い炭素は ¹³C の信号へ、炭素に付かない H（OH・NH など）は ¹H の信号へ、今までどおり入る。
//   積分は、単位の H も含めて ¹H の信号の側で数える。
// 先につなぐ形だと、δC の読みの粗さ（0.1〜0.3 ppm）で近い ¹³C の信号を取り違え、正しい帰属が候補から消える（docs/codex_panel_20261202/判定_20261202.md の 3 節・8 節）。
(function (root, f) { if (typeof module === 'object' && module.exports) module.exports = f(require('./assign.js')); else root.NMRHsqc = f(root.NMRAssign); })(this, function (A) {
  'use strict';
  var DEF = {
    wC: 0.75, wH: 0.075,   // 交差ピークの座標と 1D の信号の差の上限（ppm）
    sC: 0.2, sH: 0.02,     // 座標のずれの幅（ppm）。点は (差 ÷ 幅)² ÷ 2
    missPen: 2,            // 交差ピークの支えが無い単位（見えていない交差ピーク）。欠ける割合 p なら −ln p が目安（15 % で 1.9、5 % で 3）
    fakePen: 3,            // どの単位も使わなかった交差ピーク（偽物・不純物）
    bareKeep: 8            // 支えの無い選択肢を、単位ごとにいくつ残すか
  };
  // cGroups・hGroups：lib/molgroups.js の組に pred・scale を付けた物。cSignals：[{id, ppm}]、hSignals：[{id, ppm, nH}]、
  // peaks：[{id, c, h, phase?}]（phase は位相つき HSQC の向き：'up' = CH・CH₃、'down' = CH₂。無くてよい）。信号と交差ピークの id は互いに重ならないこと。
  // 返す値：{ groups, signals, unitOf: {炭素の組の id: H の組の id}, split(map) → { c: {炭素の組の id: [¹³C の信号]}, h: {H の組の id: [¹H の信号]} } }
  function build(cGroups, hGroups, cSignals, hSignals, peaks, options) {
    var O = {}, k; for (k in DEF) O[k] = DEF[k]; for (k in (options || {})) O[k] = options[k];
    var P = A._opt(options);
    var hByParent = {}; hGroups.forEach(function (g) { if (g.on === 'C' && g.parents && g.parents.length === 1) hByParent[g.parents[0]] = g; });
    var unitOf = {}, inUnit = {};
    cGroups.forEach(function (g) { var gh = g.nH > 0 && g.atoms.length === 1 ? hByParent[g.atoms[0]] : null; if (gh) { unitOf[g.id] = gh.id; inUnit[gh.id] = g.id; } });
    // 等価な炭素が複数ある組（atoms が 2 つ以上）：H の組は親が複数になる。親の集まりが同じ H の組を探す
    cGroups.forEach(function (g) {
      if (unitOf[g.id] || !(g.nH > 0)) return;
      var key = g.atoms.slice().sort(function (a, b) { return a - b; }).join(',');
      hGroups.some(function (h) { if (inUnit[h.id] || h.on !== 'C' || !h.parents) return false; if (h.parents.slice().sort(function (a, b) { return a - b; }).join(',') === key) { unitOf[g.id] = h.id; inUnit[h.id] = g.id; return true; } return false; });
    });
    var hById = {}; hGroups.forEach(function (g) { hById[g.id] = g; });
    var near = peaks.map(function (p) {
      return { p: p, cs: cSignals.filter(function (s) { return Math.abs(s.ppm - p.c) <= O.wC; }), hs: hSignals.filter(function (s) { return Math.abs(s.ppm - p.h) <= O.wH; }) };
    });
    var link = function (p, c, h) { var a = (p.c - c.ppm) / O.sC, b = (p.h - h.ppm) / O.sH; return a * a / 2 + b * b / 2; };
    var sc = function (g, s) { return A.shiftCost(g.pred, s.ppm, g.scale, P.nu); };
    var signals = cSignals.map(function (s) { return { id: s.id, nucleus: '13C', ppm: s.ppm, cHallowed: s.cHallowed, cH: s.cH, ignore: s.ignore }; })
      .concat(hSignals.map(function (s) { return { id: s.id, nucleus: '1H', ppm: s.ppm, nH: s.nH, mult: s.mult, ignore: s.ignore }; }))
      .concat(peaks.map(function (p) { return { id: p.id, nucleus: 'HSQC', ppm: p.c, emptyPen: O.fakePen, evidence: true }; }));
    var groups = cGroups.map(function (g) {
      var gh = unitOf[g.id] ? hById[unitOf[g.id]] : null;
      if (!gh) return g;
      var list = [], cC = {}, cH = {}, sup = [];
      cSignals.forEach(function (c) { cC[c.id] = sc(g, c) + A._typeCost(g, c, P); });   // ¹³C の信号に DEPT などの型（cH・cHallowed）があれば、1D の時と同じ減点（型が無ければ 0）
      hSignals.forEach(function (h) { cH[h.id] = sc(gh, h); });
      near.forEach(function (n) {
        var tp = n.p.phase && ((n.p.phase === 'down') !== (g.nH === 2)) ? P.typePen : 0;
        n.cs.forEach(function (c) { n.hs.forEach(function (h) { sup.push({ x: n.p, c: c, h: h, tp: tp, cost: cC[c.id] + cH[h.id] + link(n.p, c, h) + tp }); }); });
      });
      sup.forEach(function (a) { list.push({ cost: a.cost, put: [[a.c.id, 1], [a.h.id, gh.count], [a.x.id, 1]] }); });
      if (gh.splitShares) for (var i = 0; i < sup.length; i++) for (var j = i + 1; j < sup.length; j++) {
        var a = sup[i], b = sup[j]; if (a.c !== b.c || a.h === b.h || a.x === b.x) continue;
        list.push({ cost: cC[a.c.id] + cH[a.h.id] + cH[b.h.id] + link(a.x, a.c, a.h) + link(b.x, b.c, b.h) + P.splitPen + a.tp + b.tp,
          put: [[a.c.id, 1], [a.h.id, gh.count / 2], [b.h.id, gh.count / 2], [a.x.id, 1], [b.x.id, 1]] });
      }
      var bare = []; cSignals.forEach(function (c) { hSignals.forEach(function (h) { bare.push({ cost: cC[c.id] + cH[h.id] + O.missPen, put: [[c.id, 1], [h.id, gh.count]] }); }); });
      bare.sort(function (x, y) { return x.cost - y.cost; }); bare.slice(0, O.bareKeep).forEach(function (o) { list.push(o); });
      return { id: g.id, nucleus: 'unit', count: 1, pred: g.pred, scale: g.scale, splitShares: gh.splitShares, optionList: list };
    }).concat(hGroups.filter(function (g) { return !inUnit[g.id]; }));
    var isC = {}, isH = {}; cSignals.forEach(function (s) { isC[s.id] = 1; }); hSignals.forEach(function (s) { isH[s.id] = 1; });
    function split(map) {
      var c = {}, h = {};
      cGroups.forEach(function (g) { var ids = map[g.id] || []; c[g.id] = ids.filter(function (id) { return isC[id]; }); if (unitOf[g.id]) h[unitOf[g.id]] = ids.filter(function (id) { return isH[id]; }); });
      hGroups.forEach(function (g) { if (!inUnit[g.id]) h[g.id] = map[g.id] || []; });
      return { c: c, h: h };
    }
    return { groups: groups, signals: signals, unitOf: unitOf, split: split };
  }
  return { build: build, DEFAULTS: DEF };
});
