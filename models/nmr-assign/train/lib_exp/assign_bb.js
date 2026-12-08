// SPDX-License-Identifier: MIT
// 評価の道具（exp_joint3.cjs）専用。推論（js/assign.js）は、この探索を取り込んだ後の版。
// 試し（2026-12-02）：割り当ての探索を、動く下限と動く順番に替えた物。点の定義は assign.js と同じ（選択肢の点＋信号の側の点）。
//   solve(groups, signals, constraints, options) → { solutions: [{cost, map}], stats }
// assign.js との違い（探索のしかただけ。最後まで回れば、上位 k 案の点は同じになる）：
//   1. 残りの組の下限を、今の信号の埋まり具合で毎回作り直す。選択肢の点に「今そこへ足すと増える分」（積分の超過、重なり）を足した最小。
//      信号の側の点は荷に対して凸なので、残りの組それぞれの「今の荷での増分」の和は、実際の増分の下限になる。
//   2. 次に決める組を、1 位と 2 位の差（その時点の値）が大きい組から選ぶ。
//   3. もう誰も入れない信号の空・足りない積分、残りの組の数では埋めきれない空の信号、残りの H の数では埋めきれない積分を、先に数える。
// 選択肢は lib_exp/assign_hsqc.js の作り方（optionList・nuclei・optWindow・信号ごとの emptyPen・optional を含む）をそのまま使う。
(function (root, f) { if (typeof module === 'object' && module.exports) module.exports = f(require('./assign_hsqc.js')); else root.NMRAssignBB = f(root.NMRAssign); })(this, function (AX) {
  'use strict';
  function solve(groups, signals, constraints, options_) {
    var O = AX._opt(options_), t0 = Date.now();
    var fixed = (constraints && constraints.fixed) || {}, excluded = {};
    ((constraints && constraints.excluded) || []).forEach(function (p) { (excluded[p[0]] = excluded[p[0]] || {})[p[1]] = 1; });
    var gs = groups.filter(function (g) { return isFinite(g.pred) && g.scale > 0; });
    var skipped = groups.filter(function (g) { return gs.indexOf(g) < 0; }).map(function (g) { return g.id; });
    var S = signals.length, sidx = {}; signals.forEach(function (s, i) { sidx[s.id] = i; });
    var cutTotal = 0, infeasible = [];
    var items = gs.map(function (g) {
      var o = AX._options(g, signals, O, fixed, excluded); cutTotal += o.cut; if (!o.list.length) infeasible.push(g.id);
      var maxH = 0, maxSlots = 0;
      var opts = o.list.map(function (x) {
        var idx = x.put.map(function (p) { return sidx[p[0]]; }), amt = x.put.map(function (p) { return p[1]; }), h = 0, slots = 0;
        for (var q = 0; q < idx.length; q++) { if (signals[idx[q]].nH != null) h += amt[q]; else slots++; }
        if (h > maxH) maxH = h; if (slots > maxSlots) maxSlots = slots;
        return { cost: x.cost, put: x.put, idx: idx, amt: amt };
      });
      return { g: g, opts: opts, maxH: maxH, maxSlots: maxSlots };
    });
    if (infeasible.length) return { solutions: [], stats: { nodes: 0, truncated: false, cutOptions: cutTotal, infeasible: infeasible, skipped: skipped, ms: 0 } };
    var n = items.length, loadH = new Float64Array(S), loadN = new Int32Array(S), done = new Uint8Array(n), pick = new Array(n);
    var sNH = signals.map(function (s) { return s.nH != null ? s.nH : -1; }), sIgn = signals.map(function (s) { return !!s.ignore; });
    var sEmpty = signals.map(function (s) { return s.optional ? 0 : (s.emptyPen != null ? s.emptyPen : O.emptyPen); });
    var sEvid = signals.map(function (s) { return !!s.evidence; }), hasEvid = sEvid.some(Boolean), byKey = {};
    var pool = [], nodes = 0, truncated = false, reach = new Int32Array(S), stamp = 0;
    var worst = function () { return pool.length < O.k ? Infinity : pool[pool.length - 1].cost; };
    // 選択肢を今の荷に足した時に増える、信号の側の点
    function marg(o) {
      var c = 0;
      for (var q = 0; q < o.idx.length; q++) {
        var i = o.idx[q];
        if (sIgn[i]) { c += O.impurityUsePen; continue; }
        if (sNH[i] >= 0) { var before = loadH[i] - sNH[i], after = before + o.amt[q]; c += O.intPen * ((after > 0 ? after : 0) - (before > 0 ? before : 0)); }
        else if (loadN[i] >= 1) c += O.overlapPen;
      }
      return c;
    }
    function overNow() {   // 今の荷での、超過と重なりの点（これ以上割り当てても減らない分）
      var c = 0;
      for (var i = 0; i < S; i++) {
        if (sIgn[i]) { c += O.impurityUsePen * loadN[i]; continue; }
        if (sNH[i] >= 0) { if (loadH[i] > sNH[i]) c += O.intPen * (loadH[i] - sNH[i]); }
        else if (loadN[i] > 1) c += O.overlapPen * (loadN[i] - 1);
      }
      return c;
    }
    function fullCost() {
      var c = 0;
      for (var i = 0; i < S; i++) {
        if (sIgn[i]) { c += O.impurityUsePen * loadN[i]; continue; }
        if (sNH[i] >= 0) c += O.intPen * Math.abs(loadH[i] - sNH[i]);
        else { if (loadN[i] > 1) c += O.overlapPen * (loadN[i] - 1); if (loadN[i] === 0) c += sEmpty[i]; }
      }
      return c;
    }
    function rec(left, cost) {
      if (truncated) return;
      if (++nodes > O.maxNodes || ((nodes & 255) === 0 && Date.now() - t0 > O.maxMs)) { truncated = true; return; }
      if (left === 0) {
        var total = cost + fullCost();
        if (total < worst()) {
          var map = {}; for (var q = 0; q < n; q++) map[items[q].g.id] = pick[q].put.map(function (p) { return p[0]; });
          var ordered = {}; gs.forEach(function (g) { ordered[g.id] = map[g.id]; });
          // 4. 証拠の信号（evidence：交差ピーク）だけが違う案は、同じ帰属。いちばん点の良い 1 つだけを残す（上位 k 案は、帰属が互いに違う k 案）
          var key = null;
          if (hasEvid) {
            key = gs.map(function (g) { return ordered[g.id].filter(function (id) { return !sEvid[sidx[id]]; }).sort().join('+'); }).join('|');
            var old = byKey[key];
            if (old) { if (old.cost <= total) return; pool.splice(pool.indexOf(old), 1); }
          }
          var ent = { cost: total, map: ordered, key: key };
          if (hasEvid) byKey[key] = ent;
          pool.push(ent);
          pool.sort(function (a, b) { return a.cost - b.cost; });
          if (pool.length > O.k) { var out = pool.pop(); if (hasEvid) delete byKey[out.key]; }
        }
        return;
      }
      // 残りの組の下限と、次に決める組
      stamp++;
      var lb = 0, best = -1, bestRegret = -1, bestM1 = 0, supplyH = 0, supplySlots = 0;
      for (var i = 0; i < n; i++) {
        if (done[i]) continue;
        var it = items[i], m1 = Infinity, m2 = Infinity;
        for (var j = 0; j < it.opts.length; j++) {
          var o = it.opts[j]; if (o.cost >= m2) break;   // 選択肢は点の順。増分は 0 以上なので、ここから先は 2 位を更新しない
          var v = o.cost + marg(o); if (v < m1) { m2 = m1; m1 = v; } else if (v < m2) m2 = v;
        }
        for (j = 0; j < it.opts.length; j++) { var ix = it.opts[j].idx; for (var q2 = 0; q2 < ix.length; q2++) reach[ix[q2]] = stamp; }
        lb += m1; supplyH += it.maxH; supplySlots += it.maxSlots;
        var regret = m2 - m1; if (regret > bestRegret) { bestRegret = regret; best = i; bestM1 = m1; }
      }
      var w = worst(), base = cost + overNow();
      if (base + lb >= w) return;
      // 埋まらない信号
      var dead = 0, liveSlots = 0, liveDef = 0, minEmpty = Infinity;
      for (i = 0; i < S; i++) {
        if (sIgn[i]) continue;
        if (sNH[i] >= 0) { var d = sNH[i] - loadH[i]; if (d > 0) { if (reach[i] !== stamp) dead += O.intPen * d; else liveDef += d; } }
        else if (loadN[i] === 0 && sEmpty[i] > 0) { if (reach[i] !== stamp) dead += sEmpty[i]; else { liveSlots++; if (sEmpty[i] < minEmpty) minEmpty = sEmpty[i]; } }
      }
      if (liveDef > supplyH) dead += O.intPen * (liveDef - supplyH);
      if (liveSlots > supplySlots) dead += minEmpty * (liveSlots - supplySlots);
      if (base + lb + dead >= w) return;
      // best の組の選択肢を、今の増分を足した点の順に試す
      var it2 = items[best], order = it2.opts.map(function (o) { return { o: o, v: o.cost + marg(o) }; }).sort(function (a, b) { return a.v - b.v; });
      done[best] = 1;
      for (var k = 0; k < order.length; k++) {
        if (base + lb - bestM1 + order[k].v + dead >= worst()) break;
        var oo = order[k].o;
        for (var p = 0; p < oo.idx.length; p++) { if (sNH[oo.idx[p]] >= 0) loadH[oo.idx[p]] += oo.amt[p]; loadN[oo.idx[p]]++; }
        pick[best] = oo; rec(left - 1, cost + oo.cost);
        for (p = 0; p < oo.idx.length; p++) { if (sNH[oo.idx[p]] >= 0) loadH[oo.idx[p]] -= oo.amt[p]; loadN[oo.idx[p]]--; }
        if (truncated) break;
      }
      done[best] = 0;
    }
    rec(n, 0);
    return { solutions: pool, stats: { nodes: nodes, truncated: truncated, cutOptions: cutTotal, infeasible: [], skipped: skipped, ms: Date.now() - t0 } };
  }
  return { solve: solve, DEFAULTS: AX.DEFAULTS, _options: AX._options, _opt: AX._opt };
});
